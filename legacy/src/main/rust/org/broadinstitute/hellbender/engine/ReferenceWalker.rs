//! ReferenceWalker traversal uses a single cached reference and visits the supplied intervals in order.
use crate::{
    cached_reference::CachingIndexedFastaSequenceFile,
    command_line_program as program,
    gatk_tool::{cli::Options, GATKTool},
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::createSetFromSequenceDictionary,
    progress_meter::ProgressMeter,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::{dictionary, pending, text, Failure, HtsResult},
    sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection,
};
use jni::{objects::JObject, JNIEnv};

#[allow(non_snake_case)]
pub(crate) trait ReferenceWalker {
    fn apply(&mut self, bases: &[u8]) -> HtsResult<()>;
    fn onTraversalSuccess(&self, env: &mut JNIEnv) -> HtsResult<()>;
}

fn traverse(
    env: &mut JNIEnv,
    reader: &mut CachingIndexedFastaSequenceFile,
    dict: &JObject,
    intervals: &[GenomeLoc],
    meter: &mut ProgressMeter,
    mut apply: impl FnMut(&[u8]) -> HtsResult<()>,
) -> HtsResult<()> {
    for interval in intervals {
        let name = env.with_local_frame(6, |env| -> HtsResult<_> {
            let rec = env
                .call_method(
                    dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[interval.index.into()],
                )?
                .l()?;
            text(env, &rec, "getSequenceName")
        })?;
        let mut locus = i64::from(interval.start);
        while locus <= i64::from(interval.stop) {
            let bases = env.with_local_frame(32, |env| -> HtsResult<_> {
                let contig = env.new_string(&name)?;
                Ok(reader.sequentialBases(env, &contig, locus, i64::from(interval.stop))?)
            })?;
            apply(&bases)?;
            let end = locus + bases.len() as i64;
            while locus < end {
                let step = (ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS
                    - meter.numRecordsProcessed()
                        % ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS)
                    .min(end - locus);
                locus += step;
                meter.update_by(env, |_| Ok(Some((name.clone(), (locus - 1) as i32))), step)?;
            }
        }
    }
    Ok(())
}

pub(crate) fn run(
    env: &mut JNIEnv,
    owner: &str,
    options: &Options,
    walker: &mut impl ReferenceWalker,
) -> HtsResult<()> {
    program::toolInfo(env, owner, "Initializing engine")?;
    (|| -> HtsResult<()> {
        let master = GATKTool::loadMasterSequenceDictionary(env, options)?;
        let path = options
            .referenceArguments
            .getReferencePath(env)?
            .ok_or_else(|| Failure(2, "A reference is required for this tool".into()))?;
        crate::reference_file_source::with_cache(env, &path, |env, reader| {
            let reference = reader.getSequenceDictionary(env)?;
            let reads = if options.inputs.is_empty() {
                None
            } else {
                Some(GATKTool::initializeReads(env, options, Some(&path))?)
            };
            let work = (|| -> HtsResult<()> {
                let has_intervals = options.intervals.intervalsSpecified();
                let best = if has_intervals {
                    master.as_ref().unwrap_or(&reference)
                } else {
                    &reference
                };
                let all;
                let intervals = if has_intervals {
                    &options.intervals.getTraversalParameters(env, best)?.0
                } else {
                    all = createSetFromSequenceDictionary(env, &reference)?;
                    &all
                };
                if options
                    .sequence_dictionary_validation_arguments
                    .performSequenceDictionaryValidation()
                {
                    let read_dict = reads
                        .as_ref()
                        .map(|(engine, _)| {
                            let header = engine.getHeaderForReads(env)?;
                            dictionary(env, &header)
                        })
                        .transpose()?;
                    GATKTool::validateInputDictionaries(
                        env,
                        master.as_ref(),
                        Some(&reference),
                        read_dict.as_ref(),
                        reads.as_ref().is_some_and(|(_, cram)| *cram),
                    )?;
                }
                let mut meter = GATKTool::initializeProgressMeter(
                    options.seconds_between_updates.unwrap_or(10.0),
                    "bases",
                )?;
                program::toolInfo(env, owner, "Done initializing engine")?;
                meter.start(env)?;
                traverse(env, reader, best, intervals, &mut meter, |bases| {
                    walker.apply(bases)
                })?;
                meter.stop(env)?;
                walker.onTraversalSuccess(env)
            })()
            .map_err(|error| pending(env, error));
            let closed = reads.map_or(Ok(()), |(source, _)| source.close(env));
            work.and(closed)
        })
    })()
    .map_err(|error| pending(env, error))
}
