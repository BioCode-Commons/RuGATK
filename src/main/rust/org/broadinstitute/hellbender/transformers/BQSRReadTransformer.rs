//! BQSR posterior quality reduction; datum implementations retain their cached empirical quality.
#![allow(non_snake_case)]
pub fn hierarchicalBayesianQualityEstimate<E>(
    priorQualityScore: f64,
    read_group: impl FnOnce(f64) -> Result<Option<f64>, E>,
    reported_quality: impl FnOnce(f64) -> Result<Option<f64>, E>,
    special_covariates: impl FnOnce(f64, &mut dyn FnMut(f64)) -> Result<(), E>,
) -> Result<f64, E> {
    let empirical = read_group(priorQualityScore)?.unwrap_or(priorQualityScore);
    let posterior = reported_quality(empirical)?.unwrap_or(empirical);
    let mut delta = 0.0;
    special_covariates(posterior, &mut |quality| delta += quality - posterior)?;
    Ok(posterior + delta)
}

pub fn getBoundedIntegerQual(quality: f64) -> i8 {
    let rounded = (if quality > 0.0 {
        quality + 0.5
    } else {
        quality - 0.5
    }) as i32;
    rounded.clamp(1, 93) as i8
}

#[cfg(feature = "jvm-free")]
mod local {
    use super::{getBoundedIntegerQual, hierarchicalBayesianQualityEstimate};
    use crate::{
        apply_bqsr_arguments::ApplyBQSRArgumentCollection,
        context_covariate::{ContextCovariate, ContextSize},
        cycle_covariate::{cycleKey, ReadCycle},
        failure::{Failure, HtsResult},
        recalibration_report::{QualityDatums, RecalibrationReport},
        variant_walker::native::user,
    };
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag, SAMTagValue, SAMUtils};
    use std::sync::Arc;
    fn gatk(message: impl std::fmt::Display) -> Failure {
        Failure(
            3,
            format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
        )
    }

    pub(crate) struct BQSRReadTransformer {
        header: Arc<SAMFileHeader>,
        report: RecalibrationReport,
        context: ContextCovariate,
        args: ApplyBQSRArgumentCollection,
        staticQuantizedMapping: Option<[u8; 94]>,
        contexts: Vec<i32>,
        cycles: Vec<i32>,
    }
    impl BQSRReadTransformer {
        pub(crate) fn new(
            header: Arc<SAMFileHeader>,
            mut report: RecalibrationReport,
            mut args: ApplyBQSRArgumentCollection,
        ) -> HtsResult<Self> {
            let options = &mut args.unique;
            report
                .quantization
                .quantizeQualityScores(options.quantizationLevels);
            let contextSize = |size| {
                ContextSize::new(size).ok_or_else(|| user(format!("Invalid context size {size}")))
            };
            let context = ContextCovariate::new(
                contextSize(report.arguments.MISMATCHES_CONTEXT_SIZE)?,
                contextSize(report.arguments.INDELS_CONTEXT_SIZE)?,
            );
            let staticQuantizedMapping = if options.staticQuantizationQuals.is_empty() {
                None
            } else {
                Some(
                    crate::compare_base_qualities::constructStaticQuantizedMapping(
                        std::mem::take(&mut options.staticQuantizationQuals),
                        options.roundDown,
                    )?,
                )
            };
            Ok(Self {
                header,
                report,
                context,
                args,
                staticQuantizedMapping,
                contexts: Vec::new(),
                cycles: Vec::new(),
            })
        }
        fn computeCovariates(&mut self, read: &SAMRecord) -> HtsResult<()> {
            let bases = read.getReadBases().unwrap_or_default();
            let quals = read.getBaseQualities().unwrap_or_default();
            if bases.len() != quals.len() {
                return Err(gatk("Read length does not match quality length."));
            }
            let tail = self.report.arguments.LOW_QUAL_TAIL;
            let reverse = read.getReadNegativeStrandFlag();
            let mut left = 0;
            let mut right = quals.len();
            while right > left && (quals[right - 1] as i8) <= tail {
                right -= 1
            }
            while left < right && (quals[left] as i8) <= tail {
                left += 1
            }
            // WRITE_NS masks the low-quality ends. Clipping the entire
            // read instead supplies an empty sequence to ContextCovariate.
            let masked;
            let mut clipped = if left == right {
                &[][..]
            } else if left == 0 && right == bases.len() {
                bases
            } else {
                let mut v = bases.to_owned();
                v[..left].fill(b'N');
                v[right..].fill(b'N');
                masked = v;
                &masked
            };
            let reversed;
            if reverse {
                reversed = crate::base_utils::simpleReverseComplement(clipped);
                clipped = &reversed;
            }
            self.contexts.resize(quals.len(), 0);
            self.context.recordValues::<Failure>(
                read.getReadLength(),
                clipped,
                reverse,
                false,
                |value, _, _, offset| {
                    self.contexts[offset as usize] = value;
                    Ok(())
                },
            )?;
            let cycle = ReadCycle {
                length: read.getReadLength(),
                reverse,
                second_in_pair: read.getReadPairedFlag() && read.getFlags() & 0x80 != 0,
            };
            self.cycles.clear();
            for i in 0..cycle.length {
                self.cycles.push(
                    cycleKey(i, &cycle, false, self.report.arguments.MAXIMUM_CYCLE_VALUE)
                        .map_err(user)?,
                );
            }
            Ok(())
        }
        pub(crate) fn apply(&mut self, read: &mut SAMRecord) -> HtsResult<()> {
            if self.args.useOriginalBaseQualities {
                if let Some(quals) = crate::read_utils_native::getOriginalBaseQualities(read)? {
                    read.setBaseQualities(quals);
                }
            }
            if self.args.unique.emitOriginalQuals && !read.hasAttribute(SAMTag::OQ).map_err(user)? {
                if let Some(value) =
                    SAMUtils::phredToFastq(read.getBaseQualities()).map_err(user)?
                {
                    read.setAttribute(SAMTag::OQ, SAMTagValue::String(value))
                        .map_err(user)?;
                }
            }
            self.computeCovariates(read)?;
            read.setAttribute("BI", None).map_err(user)?;
            read.setAttribute("BD", None).map_err(user)?;
            let id = read
                .getStringAttribute(SAMTag::RG)
                .map_err(user)?
                .ok_or_else(|| gatk("Read has no read group."))?;
            let rg = self
                .header
                .getReadGroup(id)
                .ok_or_else(|| gatk(format!("Missing read group {id}")))?;
            let identifier =
                crate::read_group_covariate::getReadGroupIdentifier(rg.getPlatformUnit(), || {
                    Ok::<_, Failure>(id)
                })?;
            let mut output = read.getBaseQualities().unwrap_or_default().to_owned();
            let mapping = &self.report.quantization.quantizedQuals;
            let Some(group) = self.report.groups.get_mut(identifier) else {
                if !self.args.unique.allowMissingReadGroups {
                    return Err(gatk(format!("Read group {id} not found in the recalibration table.Set the allow-missing-read-group command line argument to ignore this error.")));
                }
                let map = self.staticQuantizedMapping.as_ref().unwrap_or(mapping);
                for q in &mut output {
                    *q = *map.get(*q as usize).ok_or("Invalid SAM quality")?;
                }
                read.setBaseQualities(output);
                return Ok(());
            };
            let datum = group
                .datum
                .as_mut()
                .ok_or_else(|| gatk(format!("readGroupDatum for {identifier} is null")))?;
            let prior = if self.args.unique.globalQScorePrior > 0.0 {
                self.args.unique.globalQScorePrior
            } else {
                datum.reportedQuality
            };
            for (i, q) in output.iter_mut().enumerate() {
                if i32::from(*q as i8) < self.args.PRESERVE_QSCORES_LESS_THAN {
                    continue;
                }
                let QualityDatums {
                    score,
                    context,
                    cycle,
                } = group
                    .quality
                    .get_mut(*q as usize)
                    .ok_or("Invalid SAM quality")?;
                let key = self.contexts[i];
                let raw = hierarchicalBayesianQualityEstimate::<Failure>(
                    prior,
                    |prior| Ok(Some(datum.getEmpiricalQuality(prior))),
                    |prior| Ok(score.as_mut().map(|d| d.getEmpiricalQuality(prior))),
                    |prior, emit| {
                        if let Some(v) = context.get(key) {
                            emit(v.getEmpiricalQuality(prior));
                        }
                        if let Some(v) = cycle.get(self.cycles[i]) {
                            emit(v.getEmpiricalQuality(prior));
                        }
                        Ok(())
                    },
                )?;
                let quantized = mapping[getBoundedIntegerQual(raw) as usize];
                *q = match &self.staticQuantizedMapping {
                    None => quantized,
                    Some(m) => *m
                        .get(quantized as usize)
                        .ok_or("Invalid quantized quality")?,
                };
            }
            read.setBaseQualities(output);
            Ok(())
        }
    }
}
#[cfg(feature = "jvm-free")]
pub(crate) use local::BQSRReadTransformer;
