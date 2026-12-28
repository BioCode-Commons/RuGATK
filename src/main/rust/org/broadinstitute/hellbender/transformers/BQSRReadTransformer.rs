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
        context_covariate::{
            getStrandedClippedBytes, getStrandedOffset, ContextCovariate, ContextSize,
        },
        cycle_covariate::{cycleKey, ReadCycle},
        failure::{Failure, HtsResult},
        queryname_sam::exception,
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

    // SAMRecordToGATKReadAdapter.setBaseQualities rejects the first signed
    // negative byte only after the whole read has been recalibrated. Remember
    // it while writing so later lookup errors still have priority.
    struct RecalibratedQualities {
        values: Vec<u8>,
        firstInvalid: Option<i8>,
    }

    impl RecalibratedQualities {
        fn new(length: usize) -> Self {
            Self { values: Vec::with_capacity(length), firstInvalid: None }
        }

        #[inline]
        fn push(&mut self, quality: u8) {
            if (quality as i8) < 0 && self.firstInvalid.is_none() {
                self.firstInvalid = Some(quality as i8);
            }
            self.values.push(quality);
        }

        fn setBaseQualities(self, read: &mut SAMRecord) -> HtsResult<()> {
            if let Some(q) = self.firstInvalid {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("Base quality score {q} is invalid"),
                ));
            }
            read.setBaseQualities(self.values);
            Ok(())
        }
    }

    // Java indexes its MAX_QUAL (254) array with a signed byte. Only the
    // first 128 entries can be selected. Scores above Q93 can reach it on
    // BAM input when a group is absent from the recalibration table.
    struct StaticMapping([u8; 128]);

    impl StaticMapping {
        fn new(levels: Vec<i32>, roundDown: bool) -> HtsResult<Self> {
            let highLevels = (levels.len() > 1 && levels.iter().any(|&q| q > 93))
                .then(|| levels.clone());
            let low = crate::compare_base_qualities::constructStaticQuantizedMapping(
                levels, roundDown,
            )?;
            let mut mapping = [low[93]; 128];
            mapping[..94].copy_from_slice(&low);
            if let Some(mut levels) = highLevels {
                levels.sort_unstable();
                let mut previous = 6_i32;
                for next in levels {
                    let start = previous.max(94);
                    let end = next.min(128);
                    if start < end {
                        if roundDown {
                            mapping[start as usize..end as usize].fill(previous as u8);
                        } else {
                            let lower = Self::qualToProb(previous);
                            let upper = Self::qualToProb(next);
                            for q in start..end {
                                let p = Self::qualToProb(q);
                                mapping[q as usize] = if p - lower > upper - p {
                                    next as u8
                                } else {
                                    previous as u8
                                };
                            }
                        }
                    }
                    previous = next;
                }
                mapping[previous.clamp(94, 128) as usize..].fill(previous as u8);
            }
            Ok(Self(mapping))
        }

        fn qualToProb(q: i32) -> f64 {
            use crate::quality_utils_bqsr::ERROR_PROB;
            // P(q) = 1 - error(q-90) / 10^9. Rounding both exponents to
            // binary64, two 1-ulp Math.pow errors and the division cost less
            // than 1e-13 relative error in the subtrahend for this range.
            // Check at compile time that both ends round to the same P(q).
            const HIGH: [f64; 69] = {
                let mut probabilities = [0.0; 69];
                let mut i = 0;
                while i < probabilities.len() {
                    let error = ERROR_PROB[i + 4] / 1.0e9;
                    let lo = 1.0 - error * (1.0 + 1.0e-13);
                    let hi = 1.0 - error * (1.0 - 1.0e-13);
                    assert!(lo == hi);
                    probabilities[i] = lo;
                    i += 1;
                }
                probabilities
            };
            match q {
                0..=93 => 1.0 - ERROR_PROB[q as usize],
                94..=162 => HIGH[(q - 94) as usize],
                // Above Q162 the error is less than half a step below 1.
                _ => 1.0,
            }
        }

        #[inline]
        fn get(&self, quality: u8) -> HtsResult<u8> {
            self.0.get(quality as usize).copied().ok_or_else(|| {
                crate::compare_matrix::out_of_bounds(i32::from(quality as i8), 254)
            })
        }
    }

    pub(crate) struct BQSRReadTransformer {
        header: Arc<SAMFileHeader>,
        report: RecalibrationReport,
        context: ContextCovariate,
        args: ApplyBQSRArgumentCollection,
        staticQuantizedMapping: Option<StaticMapping>,
        contexts: Vec<i32>,
        cycles: [Vec<i32>; 2],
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
                    StaticMapping::new(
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
                cycles: Default::default(),
            })
        }
        fn computeCovariates(
            read: &SAMRecord,
            report: &RecalibrationReport,
            context: &ContextCovariate,
            contexts: &mut Vec<i32>,
            cycles: &mut [Vec<i32>; 2],
        ) -> HtsResult<ReadCycle> {
            let bases = read.getReadBases().unwrap_or_default();
            let quals = read.getBaseQualities().unwrap_or_default();
            if bases.len() != quals.len() {
                return Err(gatk("Read length does not match quality length."));
            }
            let tail = report.arguments.LOW_QUAL_TAIL;
            let reverse = read.getReadNegativeStrandFlag();
            let clipped = getStrandedClippedBytes(bases, quals, tail, reverse);
            context.recordSubstitutionValues(quals.len(), clipped.as_ref(), contexts);
            let cycle = ReadCycle {
                length: read.getReadLength(),
                reverse,
                second_in_pair: read.getReadPairedFlag() && read.getFlags() & 0x80 != 0,
            };
            // In strand order the substitution cycles are 1..length for
            // first/unpaired reads and -1..-length for second reads. Their
            // keys do not depend on read length, so extend each prefix once.
            let keys = &mut cycles[usize::from(cycle.second_in_pair)];
            if keys.len() < quals.len() {
                let maximum = report.arguments.MAXIMUM_CYCLE_VALUE;
                if reverse && cycle.length > maximum {
                    // Java visits the last cycle first on the reverse strand.
                    cycleKey(0, &cycle, false, maximum).map_err(user)?;
                }
                let forward = ReadCycle { reverse: false, ..cycle };
                for i in keys.len() as i32..cycle.length {
                    keys.push(cycleKey(i, &forward, false, maximum).map_err(user)?);
                }
            }
            Ok(cycle)
        }
        pub(crate) fn apply(&mut self, read: &mut SAMRecord) -> HtsResult<()> {
            if self.args.useOriginalBaseQualities {
                if let Some(quals) = crate::read_utils_native::getOriginalBaseQualities(read)? {
                    read.setBaseQualities(quals);
                }
            }
            // GATKRead.getReadGroup casts the tag before emitting OQ. Keep the
            // group in the transformer's header even for headerless Spark reads.
            let rg = match read.getAttribute(SAMTag::RG).map_err(|e| exception(e.className(), e))? {
                None => None,
                Some(SAMTagValue::String(id)) => self.header.getReadGroup(id.as_str()),
                Some(value) => {
                    let class = value.className();
                    return Err(exception(
                        "java.lang.ClassCastException",
                        format!("class {class} cannot be cast to class java.lang.String ({class} and java.lang.String are in module java.base of loader 'bootstrap')"),
                    ));
                }
            };
            if self.args.unique.emitOriginalQuals
                && !read.hasAttribute(SAMTag::OQ).map_err(|e| exception(e.className(), e))?
            {
                // Emitting OQ checks the input as FASTQ (0..93). This precedes
                // covariate evaluation and is distinct from the signed-byte
                // check applied when the recalibrated qualities are installed.
                let quals = read
                    .tryGetBaseQualities()
                    .map_err(crate::queryname_sam::sam_error)?
                    .unwrap_or_default();
                let value = match SAMUtils::phredToFastqRange(quals, 0, quals.len() as i32) {
                    Ok(value) => value,
                    Err(e) if e.className() == "java.lang.IllegalArgumentException" => {
                        let label = crate::positional_downsampler_native::commonToString(read)?;
                        return Err(user(format!(
                            "Read {label} is malformed: illegal base quality encountered; {e}"
                        )));
                    }
                    Err(e) => return Err(exception(e.className(), e)),
                };
                read.setAttribute(SAMTag::OQ, SAMTagValue::String(value))
                    .map_err(|e| exception(e.className(), e))?;
            }
            // ReadGroupCovariate is the first covariate. An absent header
            // record fails here, before QualityScore, Context and Cycle. A
            // group missing only in the recalibration table is handled later.
            let rg = rg.ok_or_else(|| exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getPlatformUnit()" because "rg" is null"#,
            ))?;
            let identifier = crate::read_group_covariate::getReadGroupIdentifier(
                rg.getPlatformUnit(),
                || Ok::<_, Failure>(rg.getId().unwrap_or("null")),
            )?;
            let orientation = Self::computeCovariates(
                read, &self.report, &self.context, &mut self.contexts, &mut self.cycles,
            )?;
            read.setAttribute("BI", None).map_err(user)?;
            read.setAttribute("BD", None).map_err(user)?;
            let original = read.getBaseQualities().unwrap_or_default();
            let mapping = &self.report.quantization.quantizedQuals;
            let Some(group) = self.report.groups.get_mut(identifier) else {
                if !self.args.unique.allowMissingReadGroups {
                    let id = rg.getId().unwrap_or("null");
                    return Err(gatk(format!("Read group {id} not found in the recalibration table.Set the allow-missing-read-group command line argument to ignore this error.")));
                }
                let mut output = RecalibratedQualities::new(original.len());
                for &q in original {
                    output.push(match &self.staticQuantizedMapping {
                        Some(map) => map.get(q)?,
                        None => *mapping.get(q as usize).ok_or_else(|| exception(
                            "java.lang.IndexOutOfBoundsException",
                            format!("Index {} out of bounds for length {}", q as i8, mapping.len()),
                        ))?,
                    });
                }
                return output.setBaseQualities(read);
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
            // Preserve original offset order for empirical-quality cache
            // misses. Only the context and cycle indices follow strand order.
            let cycles = &self.cycles[usize::from(orientation.second_in_pair)];
            let mut output = RecalibratedQualities::new(original.len());
            for (i, &q) in original.iter().enumerate() {
                if i32::from(q as i8) < self.args.PRESERVE_QSCORES_LESS_THAN {
                    output.push(q);
                    continue;
                }
                let raw = if let Some(QualityDatums { score, context, cycle }) =
                    group.quality.get_mut(q as usize)
                {
                    let offset = getStrandedOffset(orientation.reverse, i as i32, orientation.length) as usize;
                    let key = self.contexts[offset];
                    hierarchicalBayesianQualityEstimate::<Failure>(
                        prior,
                        |prior| Ok(Some(datum.getEmpiricalQuality(prior))),
                        |prior| Ok(score.as_mut().map(|d| d.getEmpiricalQuality(prior))),
                        |prior, emit| {
                            if let Some(v) = context.get(key) {
                                emit(v.getEmpiricalQuality(prior));
                            }
                            if let Some(v) = cycle.get(cycles[offset]) {
                                emit(v.getEmpiricalQuality(prior));
                            }
                            Ok(())
                        },
                    )?
                } else {
                    // NestedIntegerArray.get3Keys/get4Keys return null for
                    // Q94..127, leaving only the read-group posterior.
                    datum.getEmpiricalQuality(prior)
                };
                let quantized = mapping[getBoundedIntegerQual(raw) as usize];
                output.push(match &self.staticQuantizedMapping {
                    None => quantized,
                    Some(m) => m.get(quantized)?,
                });
            }
            output.setBaseQualities(read)
        }
    }
}
#[cfg(feature = "jvm-free")]
pub(crate) use local::BQSRReadTransformer;
