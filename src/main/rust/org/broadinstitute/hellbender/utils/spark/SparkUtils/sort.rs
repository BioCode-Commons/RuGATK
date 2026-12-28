//! Local equivalent of sortByKey for partitioned input. Range boundaries
//! affect the bytes in the BAM stream and both indexes even for SINGLE.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use std::cmp::Ordering;

fn stableSort<T>(
    elements: &mut [T],
    mut comparator: impl FnMut(&T, &T) -> HtsResult<Ordering>,
) -> HtsResult<()> {
    let mut failure = None;
    elements.sort_by(|left, right| {
        if failure.is_some() {
            return Ordering::Equal;
        }
        match comparator(left, right) {
            Ok(order) => order,
            Err(e) => {
                failure = Some(e);
                Ordering::Equal
            }
        }
    });
    failure.map_or(Ok(()), Err)
}

// Spark XORShiftRandom.hashSeed applies Scala MurmurHash3.bytesHash twice
// to the big-endian bytes of the signed Long. The fixed input is eight bytes.
fn bytesHash(value: i64, mut hash: u32) -> u32 {
    let value = value as u64;
    for word in [(value >> 32) as u32, value as u32] {
        let mixed = word
            .swap_bytes()
            .wrapping_mul(0xcc9e2d51)
            .rotate_left(15)
            .wrapping_mul(0x1b873593);
        hash = (hash ^ mixed)
            .rotate_left(13)
            .wrapping_mul(5)
            .wrapping_add(0xe6546b64);
    }
    hash ^= 8;
    hash = (hash ^ (hash >> 16)).wrapping_mul(0x85ebca6b);
    hash = (hash ^ (hash >> 13)).wrapping_mul(0xc2b2ae35);
    hash ^ (hash >> 16)
}

fn byteswap32(value: u32) -> i64 {
    const MIX: u32 = (-1640532531i32) as u32;
    value.wrapping_mul(MIX).swap_bytes().wrapping_mul(MIX) as i32 as i64
}

struct XORShiftRandom(u64);
impl XORShiftRandom {
    fn new(rddId: u32, partition: u32) -> Self {
        // RangePartitioner.sketch: byteswap32(partition XOR (rdd.id << 16)).
        Self::fromSeed(byteswap32((rddId << 16) ^ partition))
    }
    fn fromSeed(seed: i64) -> Self {
        let low = bytesHash(seed, 1007110753);
        Self((u64::from(bytesHash(seed, low)) << 32) | u64::from(low))
    }
    fn next(&mut self, bits: u32) -> u64 {
        self.0 ^= self.0 << 21;
        self.0 ^= self.0 >> 35;
        self.0 ^= self.0 << 4;
        self.0 & ((1 << bits) - 1)
    }
    fn nextDouble(&mut self) -> f64 {
        ((self.next(26) << 27) | self.next(27)) as f64 / ((1u64 << 53) as f64)
    }
}

/// Spark RangePartitioner resamples only the imbalanced partitions, in
/// the order retained by PartitionPruningRDD. The sketch RDD here is the
/// keys projection, one ID after the pair RDD used for the second seed.
fn resample(
    sample: &mut Vec<(usize, f32)>,
    partitions: &[(usize, usize)],
    rddId: u32,
    fraction: f64,
) {
    let mut seeds = rupicard_jdk::java::util::random::Random::new(byteswap32(rddId.wrapping_neg()));
    let weight = (1.0 / fraction) as f32;
    for &(offset, count) in partitions {
        // java.util.Random.nextLong sign-extends both 32-bit draws.
        let seed = (i64::from(seeds.nextInt()) << 32).wrapping_add(i64::from(seeds.nextInt()));
        let mut rng = XORShiftRandom::fromSeed(seed);
        if fraction <= 0.4 {
            // Spark GapSampling.advance skips a geometrically distributed
            // number of elements before the first selection and after each hit.
            let lnq = (-fraction).ln_1p();
            let mut i = 0;
            while i < count {
                let skip = (rng.nextDouble().max(5e-11).ln() / lnq) as i32;
                i += skip as usize;
                if i < count {
                    sample.push((offset + i, weight));
                    i += 1;
                }
            }
        } else {
            for i in 0..count {
                if fraction >= 1.0 || rng.nextDouble() <= fraction {
                    sample.push((offset + i, weight));
                }
            }
        }
    }
}

fn reservoirSampleAndCount(
    count: usize,
    capacity: usize,
    rddId: u32,
    partition: u32,
) -> Vec<usize> {
    let n = capacity.min(count);
    let mut sample = (0..n).collect::<Vec<_>>();
    let mut random = XORShiftRandom::new(rddId, partition);
    for i in n..count {
        let at = (random.nextDouble() * (i + 1) as f64) as usize;
        if at < n {
            sample[at] = i;
        }
    }
    sample
}

// Keep the original Float weights, Double accumulation and inclusive
// upper bounds. Each reservoir represents one Spark partition.
fn determineBounds<T>(
    elements: &[T],
    sample: &[(usize, f32)],
    reducers: usize,
    mut compare: impl FnMut(&T, &T) -> HtsResult<Ordering>,
) -> HtsResult<Vec<usize>> {
    let n = reducers.min(sample.len());
    if n <= 1 {
        return Ok(vec![elements.len()]);
    }
    let step = sample
        .iter()
        .fold(0.0, |sum, &(_, weight)| sum + f64::from(weight))
        / (n as f64);
    let mut next = step;
    let mut cumulative = 0.0;
    let mut begin = 0;
    let mut sizes = Vec::with_capacity(n);
    for &(pos, weight) in sample {
        cumulative += f64::from(weight);
        if pos < begin || cumulative < next {
            continue;
        }
        let mut end = pos + 1;
        while end < elements.len() && compare(&elements[end], &elements[pos])? == Ordering::Equal {
            end += 1;
        }
        sizes.push(end - begin);
        begin = end;
        next += step;
        if sizes.len() == n - 1 {
            break;
        }
    }
    sizes.push(elements.len() - begin);
    Ok(sizes)
}

pub(crate) fn sortUsingElementsAsKeys<T>(
    elements: &mut [T],
    reducers: usize,
    rddId: u32,
    compare: impl FnMut(&T, &T) -> HtsResult<Ordering>,
) -> HtsResult<Vec<usize>> {
    let count = elements.len();
    sortUsingPartitionedElementsAsKeys(elements, &[count], reducers, rddId, compare)
}

pub(crate) fn sortUsingPartitionedElementsAsKeys<T>(
    elements: &mut [T],
    partitions: &[usize],
    reducers: usize,
    rddId: u32,
    mut compare: impl FnMut(&T, &T) -> HtsResult<Ordering>,
) -> HtsResult<Vec<usize>> {
    if partitions.is_empty() || partitions.iter().sum::<usize>() != elements.len() {
        return Err(crate::failure::Failure(
            3,
            "Invalid Spark sort partition sizes.".into(),
        ));
    }
    if reducers <= 1 || elements.len() <= 1 {
        stableSort(elements, compare)?;
        return Ok(vec![elements.len()]);
    }
    // Sample in input order. Sort lightweight indices to retain the original
    // stable order without cloning records for the reservoir or the shuffle.
    let sampleSize = reducers.saturating_mul(20).min(1_000_000);
    let capacity = (3 * sampleSize).div_ceil(partitions.len());
    let fraction = (sampleSize as f64 / elements.len() as f64).min(1.0);
    let mut sample = Vec::new();
    let mut imbalanced = Vec::new();
    let mut offset = 0;
    for (partition, &count) in partitions.iter().enumerate() {
        if count == 0 {
            continue;
        }
        if count as f64 * fraction > capacity as f64 {
            imbalanced.push((offset, count));
            offset += count;
            continue;
        }
        let positions = reservoirSampleAndCount(count, capacity, rddId, partition as u32);
        let weight = (count as f64 / positions.len() as f64) as f32;
        sample.extend(positions.into_iter().map(|i| (offset + i, weight)));
        offset += count;
    }
    if !imbalanced.is_empty() {
        resample(&mut sample, &imbalanced, rddId, fraction);
    }
    let mut order = (0..elements.len()).collect::<Vec<_>>();
    stableSort(&mut order, |&a, &b| compare(&elements[a], &elements[b]))?;
    let mut rank = vec![0usize; elements.len()];
    for (pos, old) in order.into_iter().enumerate() {
        rank[old] = pos;
    }
    for (i, _) in &mut sample {
        *i = rank[*i];
    }
    sample.sort_unstable_by_key(|&(pos, _)| pos);
    for i in 0..elements.len() {
        while rank[i] != i {
            let dst = rank[i];
            elements.swap(i, dst);
            rank.swap(i, dst);
        }
    }
    determineBounds(elements, &sample, reducers, compare)
}
