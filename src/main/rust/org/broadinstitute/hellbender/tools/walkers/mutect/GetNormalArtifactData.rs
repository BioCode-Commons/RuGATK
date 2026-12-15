//! Collect matched-normal evidence for the normal artifact table.
#![allow(non_snake_case)]

use crate::{
    base_utils::simpleBaseToBaseIndex,
    instance_method::invoke,
    java_stack_trace::{diagnostic, CallerScope, Site},
    locus_iterator_by_state::LocusRead,
    math_utils::maxElementIndexInt,
    normal_artifact_record::NormalArtifactRecord,
    pileup_element::CigarIndexError,
    read_pileup::ReadPileup,
    reference_context::ReferenceContext,
    reference_types::{Failure, HtsResult},
    utils::getRandomGenerator,
};
use jni::{objects::JObject, JNIEnv};

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.GetNormalArtifactData";
fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "GetNormalArtifactData.java", line)
}
fn propagate(env: &mut JNIEnv, e: impl Into<Failure>, line: i32) -> Failure {
    let _scope = CallerScope::enter(&[site("apply", line)]);
    diagnostic(env, e.into(), &CallerScope::frames())
}
fn bounds(error: CigarIndexError) -> Failure {
    Failure(3, format!("java.lang.IndexOutOfBoundsException: {error}"))
}

pub struct GetNormalArtifactData<'a> {
    normalSamples: &'a [String],
    errorProb: f64,
    data: Vec<NormalArtifactRecord>,
    rng: &'static JObject<'static>,
}
impl<'a> GetNormalArtifactData<'a> {
    pub fn new(env: &mut JNIEnv, normalSamples: &'a [String], errorProb: f64) -> HtsResult<Self> {
        Ok(Self {
            normalSamples,
            errorProb,
            data: Vec::new(),
            rng: getRandomGenerator(env)?,
        })
    }

    pub fn apply<'p>(
        &mut self,
        env: &mut JNIEnv<'p>,
        pileup: &ReadPileup<LocusRead>,
        referenceContext: &mut ReferenceContext<'_, 'p>,
    ) -> HtsResult<()> {
        // LocusRead resolves the read group against the traversal's merged header.
        let normal = |sample: Option<&str>| {
            sample.is_some_and(|name| self.normalSamples.iter().any(|s| s == name))
        };
        let normalPileup = pileup
            .makeFilteredPileup(|pe| Ok(normal(pe.getRead().getSampleName())))
            .map_err(bounds)?;
        let refBase = referenceContext
            .getBase(env)
            .map_err(|e| propagate(env, e, 112))? as u8;
        let normalCounts =
            Self::getBaseCounts(&ReadPileup::new(&normalPileup), refBase).map_err(bounds)?;
        let bestNormalAllele = maxElementIndexInt(&normalCounts);
        let normalAltCount = normalCounts[bestNormalAllele];
        let normalDepth = normalPileup.len() as i32;
        if normalAltCount == 0 || normalAltCount as f64 > 0.2 * normalDepth as f64 {
            return Ok(());
        }

        let tumorPileup = pileup
            .makeFilteredPileup(|pe| Ok(!normal(pe.getRead().getSampleName())))
            .map_err(bounds)?;
        let tumorAltCount = Self::getBaseCounts(&ReadPileup::new(&tumorPileup), refBase)
            .map_err(bounds)?[bestNormalAllele];
        let tumorDepth = tumorPileup.len() as i32;

        // Use the pinned Commons Math constructor, even when the tumor is empty.
        // The cumulative probability is evaluated only after the normal filters.
        let distribution = env
            .new_object(
                "org/apache/commons/math3/distribution/BinomialDistribution",
                "(ID)V",
                &[tumorDepth.into(), self.errorProb.into()],
            )
            .map_err(|e| propagate(env, e, 130))?;
        let distribution = env.auto_local(distribution);
        let cdf = invoke!(
            env,
            &*distribution,
            "cumulativeProbability",
            "(I)D",
            &[tumorAltCount.wrapping_sub(1).into()]
        )
        .map_err(|e| propagate(env, e, 130))?
        .d()?;
        // Both subtractions round to binary64 in the original. Keep NaN
        // propagation and the shared random stream, including rejected rows.
        let tumorPValue = 1.0 - cdf;
        let complement = 1.0 - tumorPValue;
        let downsampleProb = if complement < 0.05 { 0.05 } else { complement };
        let draw = invoke!(env, self.rng, "nextDouble", "()D", &[])
            .map_err(|e| propagate(env, e, 133))?
            .d()?;
        if draw > downsampleProb || tumorAltCount as f64 > 0.5 * tumorDepth as f64 {
            return Ok(());
        }
        let kind = if bestNormalAllele < 4 { "SNV" } else { "INDEL" };
        self.data.push(NormalArtifactRecord::new(
            normalAltCount,
            normalDepth,
            tumorAltCount,
            tumorDepth,
            downsampleProb,
            kind.into(),
        ));
        Ok(())
    }

    pub fn onTraversalSuccess(&mut self, env: &mut JNIEnv, outputTable: &JObject) -> HtsResult<()> {
        let _scope = CallerScope::enter(&[site("onTraversalSuccess", 146)]);
        NormalArtifactRecord::writeToFile(env, &self.data, outputTable)
            .map_err(|e| crate::record_table::at(e, &CallerScope::frames()))
    }

    fn getBaseCounts(
        pileup: &ReadPileup<LocusRead>,
        refBase: u8,
    ) -> Result<[i32; 6], CigarIndexError> {
        let mut counts = [0i32; 6];
        for pe in pileup.elements() {
            let index = if pe.isDeletion() {
                continue;
            } else if pe.isBeforeInsertion()? {
                4
            } else if pe.isBeforeDeletionStart()? {
                5
            } else {
                let base = pe.getBase()?;
                if base == refBase {
                    continue;
                }
                let index = simpleBaseToBaseIndex(base);
                if index == -1 {
                    continue;
                }
                index as usize
            };
            counts[index] = counts[index].wrapping_add(1);
        }
        Ok(counts)
    }
}
