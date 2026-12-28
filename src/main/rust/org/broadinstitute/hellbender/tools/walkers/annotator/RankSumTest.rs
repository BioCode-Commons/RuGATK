//! Reference versus alternate rank sums on read likelihoods.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::bestAllelesBreakingTies,
    annotation_values::empty_map,
    gatk_vcf_constants::{BASE_QUAL_RANK_SUM_KEY, MAP_QUAL_RANK_SUM_KEY, READ_POS_RANK_SUM_KEY},
    instance_method::invoke,
    per_allele_annotation::{isUsableRead, Likelihoods, Variant},
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    // No likelihoods in GenotypeGVCFs, but preserve lazy genotype decoding.
    hasGenotypes(env, vc)?;
    Ok(empty_map(env)?)
}

fn hasGenotypes(env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
    if vc.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: vc is null".into(),
        ));
    }
    let gs = invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()?;
    let gs = env.auto_local(gs);
    Ok(!gs.is_null() && !invoke!(env, &*gs, "isEmpty", "()Z", &[])?.z()?)
}

#[derive(Clone, Copy, Eq, PartialEq)]
pub enum RankSumTest {
    BaseQuality,
    MappingQuality,
    ReadPosition,
    Clipping,
    Likelihood,
}
impl RankSumTest {
    pub fn getKeyNames(self) -> [&'static str; 1] {
        match self {
            Self::BaseQuality => [BASE_QUAL_RANK_SUM_KEY],
            Self::MappingQuality => [MAP_QUAL_RANK_SUM_KEY],
            Self::ReadPosition => [READ_POS_RANK_SUM_KEY],
            Self::Clipping => crate::clipping_rank_sum_test::getKeyNames(),
            Self::Likelihood => crate::likelihood_rank_sum_test::getKeyNames(),
        }
    }

    pub fn annotateWithLikelihoods<'j>(
        self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        reads: Option<(&Variant, &Likelihoods)>,
        test: &crate::mann_whitney_u::MannWhitneyU,
    ) -> HtsResult<JObject<'j>> {
        if !hasGenotypes(env, vc)? {
            return Ok(empty_map(env)?);
        }
        let Some((variant, likelihoods)) = reads else {
            return Ok(empty_map(env)?);
        };
        let (mut reference, mut alternate) =
            self.fillQualsFromLikelihood(env, variant, likelihoods)?;
        if reference.is_empty() && alternate.is_empty() {
            return Ok(empty_map(env)?);
        }
        let result = test.testFirstDominates(env, &mut alternate, &mut reference)?;
        if result.z.is_nan() {
            return Ok(empty_map(env)?);
        }
        env.with_local_frame_returning_local(8, |env| {
            crate::annotation_utils::formatInfoResult(env, self.getKeyNames()[0], result.z, "%.3f")
        })
    }

    /// Return reference values first, in evidence order within each group.
    pub fn fillQualsFromLikelihood(
        self,
        env: &mut JNIEnv,
        vc: &Variant,
        likelihoods: &Likelihoods,
    ) -> HtsResult<(Vec<f64>, Vec<f64>)> {
        let (mut reference, mut alternate) = (vec![], vec![]);
        self.forEachUsableValue(env, vc, likelihoods, |row, value| {
            if Some(row) == likelihoods.reference {
                reference.push(value);
            } else if vc.allele_rows.contains(&row) {
                alternate.push(value);
            }
        })?;
        Ok((reference, alternate))
    }

    /// Standard rank sums pool alternate reads. The raw AS annotations
    /// retain the matrix row until the final projection into VC order.
    pub(crate) fn forEachUsableValue(
        self,
        env: &mut JNIEnv,
        vc: &Variant,
        likelihoods: &Likelihoods,
        mut visit: impl FnMut(usize, f64),
    ) -> HtsResult<()> {
        for sample in likelihoods.samples {
            let matrix = sample.likelihoods;
            if matrix.numberOfAlleles() as usize != likelihoods.allele_count
                || matrix.evidenceCount() as usize != sample.evidence.len()
            {
                return Err(Failure(
                    3,
                    "allele likelihood matrix dimensions do not match evidence".into(),
                ));
            }
            let best = bestAllelesBreakingTies(
                env,
                matrix,
                likelihoods.reference,
                likelihoods.natural_log,
            )?;
            for (ba, read) in best.zip(sample.evidence) {
                if !ba.isInformative() {
                    continue;
                }
                let usable = if self == Self::ReadPosition {
                    crate::read_pos_rank_sum_test::isUsableRead(read, vc)
                } else {
                    isUsableRead(read)
                };
                if !usable {
                    continue;
                }
                let value = match self {
                    Self::BaseQuality => {
                        crate::base_quality::getBaseQuality(read, vc)?.map(f64::from)
                    }
                    Self::MappingQuality => Some(f64::from(read.mapping_quality)),
                    Self::ReadPosition => crate::read_pos_rank_sum_test::getReadPosition(read, vc),
                    Self::Clipping => Some(crate::clipping_rank_sum_test::getElementForRead(read)),
                    Self::Likelihood => {
                        Some(crate::likelihood_rank_sum_test::getElementForRead(&ba))
                    }
                };
                if let (Some(row), Some(x)) = (ba.allele, value) {
                    if x == f64::NEG_INFINITY {
                        continue;
                    }
                    visit(row, x);
                }
            }
        }
        Ok(())
    }
}
