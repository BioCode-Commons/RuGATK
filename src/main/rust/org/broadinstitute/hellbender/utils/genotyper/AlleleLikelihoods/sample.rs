#![allow(non_snake_case)]
/// An owned sample matrix. Evidence indices refer to the caller's original
/// read list, including repeated records, and survive successive filters.
pub struct SampleEvidenceLikelihoods {
    pub(super) values: Vec<Vec<f64>>,
    pub(super) evidence: Vec<usize>,
    pub(super) filtered: Vec<usize>,
    pub(super) reference: Option<usize>,
}

impl SampleEvidenceLikelihoods {
    pub fn new(
        values: Vec<Vec<f64>>,
        evidence_count: usize,
        reference: Option<usize>,
    ) -> crate::failure::HtsResult<Self> {
        if values.iter().any(|row| row.len() != evidence_count)
            || reference.is_some_and(|r| r >= values.len())
        {
            return Err(crate::failure::Failure(
                3,
                "Invalid sample likelihood dimensions or reference allele index".into(),
            ));
        }
        Ok(Self {
            values,
            evidence: (0..evidence_count).collect(),
            filtered: Vec::new(),
            reference,
        })
    }
    pub fn rows(&self) -> &[Vec<f64>] {
        &self.values
    }
    pub fn evidence(&self) -> &[usize] {
        &self.evidence
    }
    pub fn filteredEvidence(&self) -> &[usize] {
        &self.filtered
    }

    pub fn normalizeLikelihoods(
        &mut self,
        maximumLikelihoodDifferenceCap: f64,
        symmetricallyNormalizeAllelesToReference: bool,
    ) -> crate::failure::HtsResult<()> {
        if maximumLikelihoodDifferenceCap >= 0.0 || maximumLikelihoodDifferenceCap.is_nan() {
            return Err(crate::failure::Failure(3,"java.lang.IllegalArgumentException: the minimum reference likelihood fall must be negative".into()));
        }
        if maximumLikelihoodDifferenceCap == f64::NEG_INFINITY || self.values.len() < 2 {
            return Ok(());
        }
        for r in 0..self.evidence.len() {
            self.normalizeLikelihoodsPerEvidence(
                r,
                maximumLikelihoodDifferenceCap,
                symmetricallyNormalizeAllelesToReference,
            );
        }
        Ok(())
    }
    fn normalizeLikelihoodsPerEvidence(&mut self, r: usize, cap: f64, canBeReference: bool) {
        // This search has no tie-breaking priorities, unlike annotation assignment.
        let first = usize::from(!canBeReference && self.reference == Some(0));
        let mut best = self.values[first][r];
        for (a, row) in self.values.iter().enumerate().skip(first + 1) {
            if (canBeReference || self.reference != Some(a)) && row[r] > best {
                best = row[r];
            }
        }
        let floor = best + cap;
        for row in &mut self.values {
            if row[r] < floor {
                row[r] = floor;
            }
        }
    }

    fn maximumLikelihoodOverAllAlleles(&self, r: usize) -> f64 {
        let mut maximum = f64::NEG_INFINITY;
        for row in &self.values {
            if row[r] > maximum {
                maximum = row[r];
            }
        }
        maximum
    }
    pub fn filterPoorlyModeledEvidence(
        &mut self,
        log10MinTrueLikelihood: impl FnMut(usize) -> crate::failure::HtsResult<f64>,
    ) -> crate::failure::HtsResult<()> {
        self.filterPoorlyModeledEvidenceForReads(None::<&[ruhtsjdk::htsjdk::samtools::SAMRecord]>, log10MinTrueLikelihood)
    }
    pub(crate) fn filterPoorlyModeledEvidenceForReads(
        &mut self,
        reads: Option<&[impl std::borrow::Borrow<ruhtsjdk::htsjdk::samtools::SAMRecord>]>,
        mut log10MinTrueLikelihood: impl FnMut(usize) -> crate::failure::HtsResult<f64>,
    ) -> crate::failure::HtsResult<()> {
        if self.values.is_empty() {
            return Err(crate::failure::Failure(3,"java.lang.IllegalArgumentException: unsupported for read-likelihood collections with no alleles".into()));
        }
        // Evaluate the whole sample before changing either evidence list.
        let mut remove = Vec::new();
        for (r, &read) in self.evidence.iter().enumerate() {
            if self.maximumLikelihoodOverAllAlleles(r) < log10MinTrueLikelihood(read)? {
                remove.push(r);
            }
        }
        if let Some(reads) = reads {
            use crate::haplotype_caller_genotyping_debugger::HaplotypeCallerGenotypingDebugger as Debug;
            use rupicard_jdk::java::lang::double;
            for &idx in &remove {
                if Debug::isEnabled() {
                    let read = self.evidence[idx];
                    let name = reads[read].borrow().getReadName().unwrap_or("null");
                    let max = double::toString(self.maximumLikelihoodOverAllAlleles(idx));
                    let threshold = double::toString(log10MinTrueLikelihood(read)?);
                    Debug::println(&format!("disqualified read: {idx} {name} with max likelihood {max} and threshold {threshold}"));
                }
            }
        }
        self.removeEvidenceByIndex(&remove);
        Ok(())
    }
    pub(super) fn removeEvidenceByIndex(&mut self, remove: &[usize]) {
        if remove.is_empty() {
            return;
        }
        self.filtered
            .extend(remove.iter().map(|&i| self.evidence[i]));
        compact(&mut self.evidence, remove);
        for row in &mut self.values {
            compact(row, remove);
        }
    }
}

pub(super) fn compact<T: Copy>(values: &mut Vec<T>, remove: &[usize]) {
    let mut write = remove[0];
    for (i, &r) in remove.iter().enumerate() {
        let end = remove.get(i + 1).copied().unwrap_or(values.len());
        values.copy_within(r + 1..end, write);
        write += end - r - 1;
    }
    values.truncate(write);
}
