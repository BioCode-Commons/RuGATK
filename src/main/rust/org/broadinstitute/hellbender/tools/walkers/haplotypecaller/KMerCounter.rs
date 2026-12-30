//! Counts k-mer values while preserving the original bucket traversal order.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, kmer::Kmer, queryname_sam::exception};
use rupicard_jdk::java::{lang::throwable::JdkUnsupported, util::hash_map::HashMap};
use std::fmt;

pub(crate) fn map_error(error: JdkUnsupported) -> Failure {
    Failure(JdkUnsupported::EXIT_STATUS as u8, error.to_string())
}

pub struct KMerCounter {
    countsByKMer: HashMap<Kmer, CountedKmer>,
    kmerLength: i32,
}
impl KMerCounter {
    pub fn new(kmerLength: i32) -> HtsResult<Self> {
        if kmerLength <= 0 {
            return Err(exception("java.lang.IllegalArgumentException", format!("kmerLength must be > 0 but got {kmerLength}")));
        }
        Ok(Self { countsByKMer: HashMap::new(), kmerLength })
    }
    pub fn getKmerCount(&self, kmer: &Kmer) -> HtsResult<i32> {
        Ok(self.countsByKMer.get(kmer).map_err(map_error)?.map_or(0, |value| value.count))
    }
    pub fn getKmerCountChecked(&self, kmer: Option<&Kmer>) -> HtsResult<i32> {
        self.getKmerCount(kmer.ok_or_else(|| exception("java.lang.IllegalArgumentException", "kmer cannot be null"))?)
    }
    pub fn getCountedKmers(&self) -> HtsResult<impl ExactSizeIterator<Item = &CountedKmer>> {
        self.countsByKMer.values().map_err(map_error)
    }
    pub fn getKmersWithCountsAtLeast(&self, minCount: i32) -> HtsResult<Vec<&Kmer>> {
        Ok(self.getCountedKmers()?.filter(|value| value.count >= minCount).map(|value| &value.kmer).collect())
    }
    pub fn clear(&mut self) -> HtsResult<()> {
        self.countsByKMer.clear().map_err(map_error)
    }
    pub fn addKmer(&mut self, kmer: Kmer, kmerCount: i32) -> HtsResult<()> {
        if kmer.length() != self.kmerLength {
            return Err(exception("java.lang.IllegalArgumentException", format!("bad kmer length {kmer} expected size {}", self.kmerLength)));
        }
        if kmerCount < 0 {
            return Err(exception("java.lang.IllegalArgumentException", format!("bad kmerCount {kmerCount}")));
        }
        if let Some(value) = self.countsByKMer.getMut(&kmer).map_err(map_error)? {
            value.count = value.count.wrapping_add(kmerCount);
        } else {
            self.countsByKMer.put(kmer.clone(), CountedKmer { kmer, count: kmerCount }).map_err(map_error)?;
        }
        Ok(())
    }
    pub fn toString(&self) -> HtsResult<String> {
        Ok(format!("KMerCounter{{counting {} distinct kmers\n}}", self.countsByKMer.size().map_err(map_error)?))
    }
}

pub struct CountedKmer {
    kmer: Kmer,
    count: i32,
}
impl CountedKmer {
    pub fn getKmer(&self) -> &Kmer { &self.kmer }
    pub fn getCount(&self) -> i32 { self.count }
    pub fn compareTo(&self, other: &Self) -> i32 {
        match other.count.cmp(&self.count) { std::cmp::Ordering::Less => -1, std::cmp::Ordering::Equal => 0, std::cmp::Ordering::Greater => 1 }
    }
}
impl fmt::Display for CountedKmer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "CountedKmer{{kmer='{}', count={}}}", self.kmer, self.count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;
    #[test]
    fn hc_counter_preserves_windows_counts_and_clear() {
        let backing: Rc<[u8]> = Rc::from(&b"TACGT"[..]);
        let first = Kmer::new(backing, 1, 3).unwrap();
        let same = Kmer::fromBases(Rc::from(&b"ACG"[..]));
        let mut counter = KMerCounter::new(3).unwrap();
        counter.addKmer(first, 0).unwrap();
        counter.addKmer(same.clone(), i32::MAX).unwrap();
        counter.addKmer(same.clone(), 1).unwrap();
        assert_eq!(counter.getKmerCount(&same).unwrap(), i32::MIN);
        let stored = counter.getCountedKmers().unwrap().next().unwrap();
        assert_eq!(stored.getKmer().start(), 1);
        assert!(counter.getKmersWithCountsAtLeast(0).unwrap().is_empty());
        counter.clear().unwrap();
        assert_eq!(counter.getKmerCount(&same).unwrap(), 0);
        assert_eq!(counter.toString().unwrap(), "KMerCounter{counting 0 distinct kmers\n}");
    }
}
