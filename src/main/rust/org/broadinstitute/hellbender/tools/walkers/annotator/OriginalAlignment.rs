//! Count informative ALT reads whose original alignment was on another contig.
#![allow(non_snake_case)]
use crate::{
    add_original_alignment_tags::{getOAContig, OA_TAG_NAME},
    allele_likelihoods::bestAllelesBreakingTies,
    haplotype_caller_genotyping_engine::ReadAnnotationInput,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    mutect2_filtering_engine::Mutect2FilteringEngine,
    reference_types::{Failure, HtsResult},
    sam_record_read::Attributes,
    simple_interval::SimpleInterval,
    strand_bias_test::SampleStrands,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::sync::atomic::{AtomicBool, Ordering};

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.OriginalAlignment";
pub const KEY: &str = crate::gatk_vcf_constants::ORIGINAL_CONTIG_MISMATCH_KEY;

pub fn getKeyNames() -> &'static [&'static str] {
    &[KEY]
}

#[derive(Default)]
pub struct OriginalAlignment {
    warning: AtomicBool,
}

/// The matrices are indexed by active evidence, not by SAM pool position.
pub(crate) struct Evidence<'a, 'j> {
    pub input: &'a ReadAnnotationInput<'a>,
    pub strands: &'a [SampleStrands<'a, 'j>],
    pub readsBySample: &'a [&'a [GlobalRef]],
    pub reference: Option<usize>,
}

fn site(line: i32) -> Site {
    Site::new(OWNER, "annotate", "OriginalAlignment.java", line)
}

fn nullArgument(env: &mut JNIEnv, line: i32) -> HtsResult<Failure> {
    const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
    crate::numt_diagnostics::native_error(
        env,
        "java.lang.IllegalArgumentException",
        "java/lang/IllegalArgumentException",
        "Null object is not allowed here.",
        &[
            Site::new(UTILS, "nonNull", "Utils.java", 643),
            Site::new(UTILS, "nonNull", "Utils.java", 631),
            site(line),
        ],
    )
}

impl OriginalAlignment {
    pub(crate) fn annotate<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        interval: Option<&SimpleInterval>,
        likelihoods: Option<&Evidence>,
    ) -> HtsResult<JObject<'j>> {
        if vc.is_null() {
            return Err(nullArgument(env, 45)?);
        }
        let Some(data) = likelihoods else {
            return Err(nullArgument(env, 46)?);
        };
        env.with_local_frame_returning_local(32, |env| {
            let lods = Mutect2FilteringEngine::getTumorLogOdds(env, vc)
                .at_pending(env, site(48))?;
            let Some(lods) = lods else {
                let key = env.new_string(KEY)?;
                let message = crate::logging_utils::format(
                    env,
                    "One or more variant contexts is missing the 'TLOD' annotation, %s will not be computed for these VariantContexts",
                    &[&key],
                )?;
                if !self.warning.load(Ordering::Relaxed) {
                    crate::logging_utils::log(env, OWNER, "warn", &message)?;
                    self.warning.store(true, Ordering::Relaxed);
                }
                return Ok(crate::annotation_values::empty_map(env)?);
            };
            let index = match crate::math_utils::maxElementIndex(&lods) {
                Ok(index) => index as i32,
                Err(_) if lods.is_empty() => {
                    let math = |line| Site::new("org.broadinstitute.hellbender.utils.MathUtils",
                        "maxElementIndex", "MathUtils.java", line);
                    return Err(crate::numt_diagnostics::native_error(
                        env, "java.lang.IllegalArgumentException", "java/lang/IllegalArgumentException",
                        "array may not be empty",
                        &[Site::new("org.broadinstitute.hellbender.utils.Utils", "validateArg", "Utils.java", 798),
                          math(788), math(800), math(783), site(53)],
                    )?);
                }
                Err(error) => return Err(error),
            };
            let alt = invoke!(
                env, vc, "getAlternateAllele", "(I)Lhtsjdk/variant/variantcontext/Allele;",
                &[index.into()]
            ).at_pending(env, site(54))?.l()?;

            // The original collection is eager. Finish all likelihood searches
            // before consulting the reference or any individual read tags.
            let mut best = Vec::with_capacity(data.strands.len());
            for sample in data.strands {
                let lh = &sample.likelihoods;
                best.push(bestAllelesBreakingTies(env, lh.matrix, data.reference, lh.natural_log)
                    .at_pending(env, site(55))?.collect::<Vec<_>>());
            }
            // HC supplies the merged variant's locus. The standalone annotation
            // API has only its untrimmed call, on the same contig.
            let contig = match interval {
                Some(loc) => JObject::from(env.new_string(loc.getContig())?),
                None => invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?,
            };
            let mut count = 0_i64;
            for (s, assignments) in best.into_iter().enumerate() {
                for (i, ba) in assignments.into_iter().enumerate() {
                    let record = &data.readsBySample[s][data.input.samples[s].evidence[i]];
                    let predicate = |line| Site::new(OWNER, "lambda$annotate$0", "OriginalAlignment.java", line);
                    let mismatch = env.with_local_frame(16, |env| -> HtsResult<bool> {
                        let mut read = Attributes::new(env, record.as_obj());
                        let present = read.hasAttribute(Some(OA_TAG_NAME)).at_pending(env, predicate(59))?;
                        if !present || !ba.isInformative() {
                            return Ok(false);
                        }
                        let Some(row) = ba.allele else {
                            return Err(Failure(3, "java.lang.NullPointerException".into()));
                        };
                        let allele = data.input.alleles[row].as_obj();
                        if !invoke!(env, allele, "equals", "(Ljava/lang/Object;)Z", &[(&alt).into()])?.z()? {
                            return Ok(false);
                        }
                        let original = getOAContig(env, record.as_obj()).at_pending(env, predicate(60))?;
                        Ok(!invoke!(env, &original, "equals", "(Ljava/lang/Object;)Z", &[(&contig).into()])?.z()?)
                    }).at_pending(env, site(61))?;
                    count += i64::from(mismatch);
                }
            }
            Ok(crate::annotation_values::immutableLongMap(env, KEY, count)?)
        })
    }
}
