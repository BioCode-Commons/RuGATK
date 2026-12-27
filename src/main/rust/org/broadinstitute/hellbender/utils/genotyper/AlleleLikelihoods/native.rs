//! Mutect2 fragment grouping, applied independently to each sample matrix.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    fragment::Fragment,
    likelihood_matrix::LikelihoodMatrix,
    queryname_sam::{exception, sam_error},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_map::HashMap as JavaMap,
};
use std::collections::HashMap;

#[path = "sample.rs"]
mod sample;
pub use sample::SampleEvidenceLikelihoods;

pub struct GroupedEvidence<'a> {
    pub fragments: Vec<Fragment<'a>>,
    pub likelihoods: Vec<Vec<f64>>,
    pub isNaturalLog: bool,
}

/// A Java SAMRecord key, with the potentially fallible equality comparison
/// already resolved before entering the JDK map. The hash alone is not unique.
#[derive(Clone, Copy)]
struct ReadKey {
    hash: i32,
    first: usize,
}
impl JavaEq for ReadKey {
    fn java_equals(&self, other: &Self) -> bool {
        self.first == other.first
    }
}
impl JavaHash for ReadKey {
    fn java_hash(&self) -> i32 {
        self.hash
    }
}

fn identify(reads: &[SAMRecord]) -> HtsResult<(Vec<ReadKey>, Vec<usize>)> {
    let mut latest = Vec::with_capacity(reads.len());
    // These buckets are used for lookups only. Group iteration below uses
    // Java HashMap.computeIfAbsent in original evidence order.
    let mut head = HashMap::<i32, usize>::with_capacity(reads.len());
    let mut prev = Vec::with_capacity(reads.len());
    let mut keys = Vec::with_capacity(reads.len());
    for (i, read) in reads.iter().enumerate() {
        let hash = read.hashCode().map_err(sam_error)?;
        let mut next = head.get(&hash).copied();
        let mut first = i;
        while let Some(j) = next {
            if read.equals(&reads[j]).map_err(sam_error)? {
                first = j;
                break;
            }
            next = prev[j];
        }
        latest.push(i);
        if first == i {
            prev.push(head.insert(hash, i));
        } else {
            // fillEvidenceToIndexCache puts every record. The last equal
            // record supplies the likelihood for all equal records.
            latest[first] = i;
            prev.push(None);
        }
        keys.push(ReadKey { hash, first });
    }
    Ok((keys, latest))
}

fn byKey<K: JavaHash + JavaEq>(
    keys: impl IntoIterator<Item = K>,
) -> HtsResult<JavaMap<K, Vec<usize>>> {
    let mut groups = JavaMap::new();
    for (i, key) in keys.into_iter().enumerate() {
        let group = groups
            .computeIfAbsent(key, |_| Some(Vec::new()))
            .map_err(internal)?
            .expect("non-null evidence group");
        group.push(i);
    }
    Ok(groups)
}

/// Assumes the sample's evidence-index cache corresponds to the supplied
/// immutable reads. All groups retain input order within each fragment.
pub fn groupEvidence<'a>(
    reads: &'a [SAMRecord],
    matrix: LikelihoodMatrix<'_>,
    isNaturalLog: bool,
    independentMates: bool,
    mut warn: impl FnMut(&str),
) -> HtsResult<GroupedEvidence<'a>> {
    if reads.len() != matrix.evidenceCount() as usize {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "Evidence count must match the source matrix",
        ));
    }
    let byName;
    let byRead;
    let keys;
    let latest;
    let groups: Vec<&Vec<usize>> = if independentMates {
        (keys, latest) = identify(reads)?;
        byRead = byKey(keys.iter().copied())?;
        byRead.values().map_err(internal)?.collect()
    } else {
        if reads.iter().any(|r| r.getReadName().is_none()) {
            return Err(exception(
                "java.lang.NullPointerException",
                "element cannot be mapped to a null key",
            ));
        }
        byName = byKey(reads.iter().map(|r| r.getReadName().expect("non-null key")))?;
        (keys, latest) = identify(reads)?;
        byName.values().map_err(internal)?.collect()
    };
    let mut likelihoods = vec![vec![0.0; groups.len()]; matrix.rows().len()];
    for (j, indices) in groups.iter().enumerate() {
        for (row, out) in matrix.rows().iter().zip(&mut likelihoods) {
            // The upstream comment mentions a maximum, but groupEvidence
            // starts at positive zero and adds the ordered log likelihoods.
            for &i in indices.iter() {
                out[j] += row[latest[keys[i].first]];
            }
        }
    }
    let mut fragments = Vec::with_capacity(groups.len());
    let mut members = Vec::with_capacity(2);
    for indices in groups {
        members.clear();
        members.extend(indices.iter().map(|&i| &reads[i]));
        fragments.push(Fragment::createAndAvoidFailure(&members, &mut warn)?);
    }
    Ok(GroupedEvidence {
        fragments,
        likelihoods,
        isNaturalLog,
    })
}

/// Ordered rows correspond to the keys of the new-to-old allele map. The
/// caller supplies the existing allele list's indexOfAllele, including the
/// haplotype-specific equality rules, once per site for all samples.
pub struct AlleleIndexMap {
    oldAlleleCount: usize,
    rows: Vec<Vec<usize>>,
}

pub fn newToOldAlleleIndexMap<A, R: IntoIterator<Item = A>>(
    oldAlleleCount: usize,
    alleles: impl IntoIterator<Item = R>,
    mut indexOfAllele: impl FnMut(&A) -> Option<usize>,
    mut describe: impl FnMut(&A) -> String,
) -> HtsResult<AlleleIndexMap> {
    let mut rows = Vec::new();
    for group in alleles {
        let mut row = Vec::new();
        for old in group {
            let Some(index) = indexOfAllele(&old).filter(|i| *i < oldAlleleCount) else {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "missing old allele {} in likelihood collection ",
                        describe(&old)
                    ),
                ));
            };
            row.push(index);
        }
        // BitSet.stream() retains each index once, in increasing order.
        // An old allele may still be referenced by multiple different rows.
        row.sort_unstable();
        row.dedup();
        rows.push(row);
    }
    Ok(AlleleIndexMap {
        oldAlleleCount,
        rows,
    })
}

fn marginalLikelihoodsDirect(
    values: &[Vec<f64>],
    count: usize,
    map: &AlleleIndexMap,
) -> HtsResult<Vec<Vec<f64>>> {
    if values.len() != map.oldAlleleCount || values.iter().any(|row| row.len() != count) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "Allele likelihood matrix dimensions do not match evidence and alleles",
        ));
    }
    let mut result = Vec::with_capacity(map.rows.len());
    for row in &map.rows {
        let Some((&first, rest)) = row.split_first() else {
            result.push(vec![f64::NEG_INFINITY; count]);
            continue;
        };
        let mut marginal = values[first].clone();
        for &index in rest {
            // DoubleStream.max uses Math.max, including NaNs and signed zero.
            for (x, &y) in marginal.iter_mut().zip(&values[index]) {
                *x = rupicard_jdk::java::lang::math::max_f64(*x, y);
            }
        }
        result.push(marginal);
    }
    Ok(result)
}

/// A sample of grouped Mutect evidence has no separately filtered reads.
/// Borrow the original fragments while retaining an independent column order.
pub struct MarginalizedEvidence<'group, 'read> {
    fragments: Vec<&'group Fragment<'read>>,
    likelihoods: Vec<Vec<f64>>,
    pub isNaturalLog: bool,
}

impl<'read> GroupedEvidence<'read> {
    pub fn marginalize<'group>(
        &'group self,
        map: &AlleleIndexMap,
    ) -> HtsResult<MarginalizedEvidence<'group, 'read>> {
        let likelihoods = marginalLikelihoodsDirect(&self.likelihoods, self.fragments.len(), map)?;
        Ok(MarginalizedEvidence {
            fragments: self.fragments.iter().collect(),
            likelihoods,
            isNaturalLog: self.isNaturalLog,
        })
    }
}

impl<'group, 'read> MarginalizedEvidence<'group, 'read> {
    pub fn evidence(&self) -> &[&'group Fragment<'read>] {
        &self.fragments
    }
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.likelihoods
    }

    pub fn retainEvidence(&mut self, mut keep: impl FnMut(&Fragment<'read>) -> bool) {
        let rows = &mut self.likelihoods;
        let mut retained = 0;
        let mut source = 0;
        self.fragments.retain(|&fragment| {
            let retain = keep(fragment);
            if retain {
                if source != retained {
                    for row in &mut *rows {
                        row[retained] = row[source];
                    }
                }
                retained += 1;
            }
            source += 1;
            retain
        });
        // Java stores NaNs beyond evidenceCount. No caller can address these
        // columns through the matrix API, so keep the live prefix only.
        for row in rows {
            row.truncate(retained);
        }
    }

    pub fn retainOverlap(&mut self, interval: &crate::simple_interval::SimpleInterval) {
        self.retainEvidence(|fragment| interval.overlaps(Some(fragment.interval())));
    }
}
