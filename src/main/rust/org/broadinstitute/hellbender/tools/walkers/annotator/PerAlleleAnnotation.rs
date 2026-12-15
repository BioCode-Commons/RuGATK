//! Per-allele INFO annotations for variant calls with sample likelihoods.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::bestAllelesBreakingTies,
    cigar_utils::CigarElement,
    likelihood_matrix::LikelihoodMatrix,
    quality_utils::MAPPING_QUALITY_UNAVAILABLE,
    reference_types::{Failure, HtsResult},
};
use jni::JNIEnv;

/// Read coordinates and evidence after local assembly and realignment.
pub struct Read<'a> {
    pub start: i32,
    pub end: i32,
    pub length: i32,
    pub fragment_length: i32,
    pub mapping_quality: i32,
    pub cigar: &'a [CigarElement],
    pub qualities: &'a [i8],
}

pub struct Sample<'a> {
    pub likelihoods: LikelihoodMatrix<'a>,
    pub evidence: &'a [Read<'a>],
}

/// The caller resolves VC alleles by equality against the likelihood alleles.
/// Keep the VC order even if the reference is not matrix row zero.
pub struct Variant<'a> {
    pub start: i32,
    pub end: i32,
    pub allele_rows: &'a [usize],
}

pub struct Likelihoods<'a> {
    pub allele_count: usize,
    pub reference: Option<usize>,
    pub natural_log: bool,
    pub samples: &'a [Sample<'a>],
}

pub trait PerAlleleAnnotation {
    fn getVcfKey(&self) -> &'static str;
    fn getKeyNames(&self) -> [&'static str; 1] {
        [self.getVcfKey()]
    }
    fn includeRefAllele(&self) -> bool {
        false
    }
    fn getValueForRead(&self, read: &Read, vc: &Variant) -> HtsResult<Option<i32>>;
    fn aggregate(&self, env: &mut JNIEnv, values: &[i32]) -> HtsResult<i32>;

    fn valuesByAllele(
        &self, env: &mut JNIEnv, vc: &Variant, likelihoods: &Likelihoods,
    ) -> HtsResult<Vec<Vec<i32>>> {
        let mut values = vec![Vec::new(); likelihoods.allele_count];
        for sample in likelihoods.samples {
            let matrix = sample.likelihoods;
            if matrix.numberOfAlleles() as usize != values.len()
                || matrix.evidenceCount() as usize != sample.evidence.len()
            {
                return Err(Failure(3, "allele likelihood matrix dimensions do not match evidence".into()));
            }
            let best = bestAllelesBreakingTies(env, matrix, likelihoods.reference, likelihoods.natural_log)?;
            for (ba, read) in best.zip(sample.evidence) {
                if ba.isInformative() && isUsableRead(read) {
                    if let (Some(index), Some(value)) = (ba.allele, self.getValueForRead(read, vc)?) {
                        values[index].push(value);
                    }
                }
            }
        }
        Ok(values)
    }

    /// An absent result denotes the empty INFO map for a null likelihoods object.
    fn annotate(
        &self, env: &mut JNIEnv, vc: &Variant, likelihoods: Option<&Likelihoods>,
    ) -> HtsResult<Option<(&'static str, Vec<i32>)>> {
        let Some(likelihoods) = likelihoods else { return Ok(None) };
        let values = self.valuesByAllele(env, vc, likelihoods)?;
        let mut stats = Vec::with_capacity(vc.allele_rows.len());
        for &row in vc.allele_rows {
            if Some(row) != likelihoods.reference || self.includeRefAllele() {
                let data = values.get(row).ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
                stats.push(self.aggregate(env, data)?);
            }
        }
        Ok(Some((self.getVcfKey(), stats)))
    }
}

pub fn isUsableRead(read: &Read) -> bool {
    read.mapping_quality != 0 && read.mapping_quality != MAPPING_QUALITY_UNAVAILABLE
}
