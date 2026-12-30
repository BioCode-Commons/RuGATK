//! Nearby-kmer correction, including the original backing-window and consensus behavior.
#![allow(non_snake_case)]
use crate::{
    base_utils::isRegularBase,
    failure::HtsResult,
    hc_kmer_counter_native::KMerCounter,
    kmer::Kmer,
    queryname_sam::exception,
    read_clipper_native::ReadClipper,
    read_error_corrector_native::{CorrectedRead, ReadErrorCorrector},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{collections::HashMap, rc::Rc};

#[derive(Default, Clone, Debug)]
pub struct ReadErrorCorrectionStats {
    pub numReadsCorrected: i32,
    pub numReadsUncorrected: i32,
    pub numBasesCorrected: i32,
    pub numSolidKmers: i32,
    pub numUncorrectableKmers: i32,
    pub numCorrectedKmers: i32,
}
struct Correction {
    target: Option<Kmer>,
    indices: Vec<i32>,
    bases: Vec<u8>,
}

pub struct NearbyKmerErrorCorrector {
    pub countsByKMer: KMerCounter,
    corrections: HashMap<Kmer, Correction>,
    kmerLength: i32,
    debug: bool,
    trimLowQualityBases: bool,
    minTailQuality: i8,
    maxMismatchesToCorrect: i32,
    qualityOfCorrectedBases: i8,
    maxObservationsForKmerToBeCorrectable: i32,
    maxHomopolymerLengthInRegion: i32,
    minObservationsForKmerToBeSolid: i32,
    pub readErrorCorrectionStats: ReadErrorCorrectionStats,
    pub debugMessages: Vec<String>,
}
impl NearbyKmerErrorCorrector {
    pub fn new(kmerLength: i32, minTailQuality: i8, minObservationsForKmerToBeSolid: i32,
        debug: bool, fullReferenceWithPadding: &[u8]) -> HtsResult<Self> {
        Self::withOptions(kmerLength, 2, 1, 30, minObservationsForKmerToBeSolid,
            false, minTailQuality, debug, fullReferenceWithPadding)
    }
    #[allow(clippy::too_many_arguments)]
    pub fn withOptions(kmerLength: i32, maxMismatchesToCorrect: i32,
        maxObservationsForKmerToBeCorrectable: i32, qualityOfCorrectedBases: i8,
        minObservationsForKmerToBeSolid: i32, trimLowQualityBases: bool,
        minTailQuality: i8, debug: bool, fullReferenceWithPadding: &[u8]) -> HtsResult<Self> {
        if kmerLength <= 0 {
            return Err(exception("java.lang.IllegalArgumentException", format!("kmerLength must be > 0 but got {kmerLength}")));
        }
        if maxMismatchesToCorrect <= 0 {
            return Err(exception("java.lang.IllegalArgumentException", format!("maxMismatchesToCorrect must be >= 1 but got {maxMismatchesToCorrect}")));
        }
        if !(2..=60).contains(&qualityOfCorrectedBases) {
            return Err(exception("java.lang.IllegalArgumentException", format!("qualityOfCorrectedBases must be >= 2 and <= MAX_REASONABLE_Q_SCORE but got {qualityOfCorrectedBases}")));
        }
        Ok(Self {
            countsByKMer: KMerCounter::new(kmerLength)?, corrections: HashMap::new(),
            kmerLength, debug, trimLowQualityBases, minTailQuality, maxMismatchesToCorrect,
            qualityOfCorrectedBases, maxObservationsForKmerToBeCorrectable,
            maxHomopolymerLengthInRegion: Self::computeMaxHLen(fullReferenceWithPadding),
            minObservationsForKmerToBeSolid, readErrorCorrectionStats: ReadErrorCorrectionStats::default(),
            debugMessages: Vec::new(),
        })
    }
    pub fn maxHomopolymerLengthInRegion(&self) -> i32 { self.maxHomopolymerLengthInRegion }
    fn computeMaxHLen(reference: &[u8]) -> i32 {
        let mut run = 1;
        let mut maximum = 1;
        for pair in reference.windows(2) {
            run = if pair[0] == pair[1] { run + 1 } else { 1 };
        }
        // The original update is after the loop: preserve its final-run
        // result even when an earlier homopolymer is longer.
        maximum = maximum.max(run);
        maximum
    }
    pub fn addReadKmers(&mut self, read: &SAMRecord) -> HtsResult<()> {
        // All windows of one read share its copied backing array. Retain the
        // first inserted key's offset and backing bytes when equal keys recur.
        let bases: Rc<[u8]> = Rc::from(read.getReadBases().unwrap_or_default());
        let length = self.kmerLength as usize;
        if bases.len() >= length {
            for offset in 0..=bases.len() - length {
                self.countsByKMer.addKmer(Kmer::new(bases.clone(), offset as i32, self.kmerLength)?, 1)?;
            }
        }
        Ok(())
    }
    pub fn addReadsToKmers(&mut self, reads: &[SAMRecord]) -> HtsResult<()> {
        for read in reads { self.addReadKmers(read)?; }
        if self.debug {
            for k in self.countsByKMer.getCountedKmers()? {
                self.debugMessages.push(format!("{}\t{}\n", k.getKmer(), k.getCount()));
            }
        }
        Ok(())
    }
    fn computeKmerCorrectionMap(&mut self) -> HtsResult<()> {
        for value in self.countsByKMer.getCountedKmers()? {
            if value.getCount() >= self.minObservationsForKmerToBeSolid {
                self.corrections.insert(value.getKmer().clone(), Correction {
                    target: Some(value.getKmer().clone()), indices: Vec::new(), bases: Vec::new(),
                });
                self.readErrorCorrectionStats.numSolidKmers = self.readErrorCorrectionStats.numSolidKmers.wrapping_add(1);
            } else if value.getCount() <= self.maxObservationsForKmerToBeCorrectable {
                let correction = Self::findNearestNeighbor(value.getKmer(), &self.countsByKMer, self.maxMismatchesToCorrect)?;
                // The original always returns a Pair, even if its target is null.
                self.corrections.insert(value.getKmer().clone(), correction);
                self.readErrorCorrectionStats.numCorrectedKmers = self.readErrorCorrectionStats.numCorrectedKmers.wrapping_add(1);
            }
        }
        Ok(())
    }
    fn findNearestNeighbor(kmer: &Kmer, counts: &KMerCounter, maxDistance: i32) -> HtsResult<Correction> {
        if maxDistance < 1 { return Err(exception("java.lang.IllegalArgumentException", "countsByKMer")); }
        let length = maxDistance.wrapping_add(1);
        if length < 0 { return Err(exception("java.lang.NegativeArraySizeException", length.to_string())); }
        let mut indices = Vec::new();
        indices.try_reserve_exact(length as usize).map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
        indices.resize(length as usize, 0);
        let mut bases = vec![0; length as usize];
        let mut result = Correction { target: None, indices: indices.clone(), bases: bases.clone() };
        let mut minimum = i32::MAX;
        for candidate in counts.getCountedKmers()? {
            if candidate.getKmer() == kmer { continue; }
            // Do not restrict candidates to solid kmers: the original code does not.
            let distance = kmer.getDifferingPositions(candidate.getKmer(), maxDistance, &mut indices, &mut bases)?;
            if distance >= 0 && distance < minimum {
                minimum = distance;
                result.target = Some(candidate.getKmer().clone());
                result.indices.clone_from(&indices);
                result.bases.clone_from(&bases);
            }
        }
        Ok(result)
    }
    fn buildCorrectionMap(&self, bases: &[u8]) -> HtsResult<CorrectionSet> {
        let mut result = CorrectionSet::new(bases.len() as i32)?;
        let bases: Rc<[u8]> = Rc::from(bases);
        if bases.len() >= self.kmerLength as usize {
            for offset in 0..=bases.len() - self.kmerLength as usize {
                let kmer = Kmer::new(bases.clone(), offset as i32, self.kmerLength)?;
                if let Some(correction) = self.corrections.get(&kmer) {
                    if correction.target.as_ref().is_some_and(|target| target != &kmer) {
                        for (&index, &base) in correction.indices.iter().zip(&correction.bases) {
                            result.add((offset as i32).wrapping_add(index), base)?;
                        }
                    }
                }
            }
        }
        Ok(result)
    }
    fn correctRead<'a>(&mut self, input: &'a SAMRecord) -> HtsResult<CorrectedRead<'a>> {
        let mut bases = input.getReadBases().unwrap_or_default().to_vec();
        let mut quals = input.getBaseQualities().unwrap_or_default().to_vec();
        let mut corrections = self.buildCorrectionMap(&bases)?;
        let mut corrected = false;
        for offset in 0..bases.len() {
            if let Some(base) = corrections.getConsensusCorrection(offset as i32)? {
                if base != bases[offset] {
                    bases[offset] = base;
                    let length = quals.len();
                    *quals.get_mut(offset).ok_or_else(|| crate::kmer::bounds(offset as i32, length))? = self.qualityOfCorrectedBases as u8;
                    corrected = true;
                }
            }
            // This counter increments for every visited base, including unchanged bases.
            self.readErrorCorrectionStats.numBasesCorrected = self.readErrorCorrectionStats.numBasesCorrected.wrapping_add(1);
        }
        if corrected {
            self.readErrorCorrectionStats.numReadsCorrected = self.readErrorCorrectionStats.numReadsCorrected.wrapping_add(1);
            let mut read = Box::new(input.clone());
            read.setBaseQualities(quals);
            read.setReadBases(bases);
            Ok(CorrectedRead::Changed(read))
        } else {
            self.readErrorCorrectionStats.numReadsUncorrected = self.readErrorCorrectionStats.numReadsUncorrected.wrapping_add(1);
            Ok(CorrectedRead::Original(input))
        }
    }
    fn trim<'a>(&self, read: CorrectedRead<'a>) -> HtsResult<CorrectedRead<'a>> {
        if read.getReadLength() == 0 { return Ok(read); }
        let quals = read.getBaseQualities().unwrap_or_default();
        let last = read.getReadLength() as usize - 1;
        let end = *quals.get(last).ok_or_else(|| crate::kmer::bounds(last as i32, quals.len()))? as i8;
        let start = *quals.first().ok_or_else(|| crate::kmer::bounds(0, quals.len()))? as i8;
        if start > self.minTailQuality && end > self.minTailQuality { return Ok(read); }
        let mut owned = match read { CorrectedRead::Original(value) => Box::new(value.clone()), CorrectedRead::Changed(value) => value };
        ReadClipper::default().hardClipLowQualEnds(&mut owned, self.minTailQuality)?;
        Ok(CorrectedRead::Changed(owned))
    }
}
impl ReadErrorCorrector for NearbyKmerErrorCorrector {
    fn correctReads<'a>(&mut self, reads: &'a [SAMRecord]) -> HtsResult<Vec<CorrectedRead<'a>>> {
        self.computeKmerCorrectionMap()?;
        let mut result = Vec::with_capacity(reads.len());
        for read in reads {
            let corrected = self.correctRead(read)?;
            result.push(if self.trimLowQualityBases { self.trim(corrected)? } else { corrected });
        }
        if self.debug {
            let s = &self.readErrorCorrectionStats;
            self.debugMessages.extend([
                format!("Number of corrected bases:{}", s.numBasesCorrected),
                format!("Number of corrected reads:{}", s.numReadsCorrected),
                format!("Number of skipped reads:{}", s.numReadsUncorrected),
                format!("Number of solid kmers:{}", s.numSolidKmers),
                format!("Number of corrected kmers:{}", s.numCorrectedKmers),
                format!("Number of uncorrectable kmers:{}", s.numUncorrectableKmers),
            ]);
        }
        Ok(result)
    }
}

pub struct CorrectionSet { corrections: Vec<Vec<u8>> }
impl CorrectionSet {
    pub fn new(size: i32) -> HtsResult<Self> {
        if size < 0 { return Err(exception("java.lang.IllegalArgumentException", format!("Illegal Capacity: {size}"))); }
        Ok(Self { corrections: vec![Vec::new(); size as usize] })
    }
    pub fn add(&mut self, offset: i32, base: u8) -> HtsResult<()> {
        if offset < 0 || offset as usize >= self.corrections.len() {
            return Err(exception("java.lang.IllegalStateException", "Bad entry into CorrectionSet: offset > size"));
        }
        if isRegularBase(base) { self.corrections[offset as usize].push(base); }
        Ok(())
    }
    pub fn get(&self, offset: i32) -> HtsResult<&[u8]> {
        self.corrections.get(offset as usize).map(Vec::as_slice).ok_or_else(|| exception("java.lang.IllegalArgumentException", "Illegal call of CorrectionSet.get(): offset must be < size"))
    }
    pub fn getConsensusCorrection(&mut self, offset: i32) -> HtsResult<Option<u8>> {
        let values = self.corrections.get_mut(offset as usize).ok_or_else(|| exception("java.lang.IllegalArgumentException", "Illegal call of CorrectionSet.getConsensusCorrection(): offset must be < size"))?;
        Ok(values.pop().filter(|last| values.iter().all(|base| base == last)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hc_correction_consensus_preserves_consumption_and_regular_base_filter() {
        let mut set = CorrectionSet::new(2).unwrap();
        set.add(0,b'A').unwrap(); set.add(0,b'A').unwrap(); set.add(0,b'N').unwrap();
        assert_eq!(set.get(0).unwrap(), b"AA");
        assert_eq!(set.getConsensusCorrection(0).unwrap(), Some(b'A'));
        assert_eq!(set.get(0).unwrap(), b"A");
        assert_eq!(set.getConsensusCorrection(0).unwrap(), Some(b'A'));
        assert_eq!(set.getConsensusCorrection(0).unwrap(), None);
        set.add(1,b'A').unwrap(); set.add(1,b'C').unwrap();
        assert_eq!(set.getConsensusCorrection(1).unwrap(), None);
        assert_eq!(set.get(1).unwrap(), b"A");
        assert_eq!(set.getConsensusCorrection(1).unwrap(), Some(b'A'));
        assert!(set.add(2,b'A').is_err());
    }
}
