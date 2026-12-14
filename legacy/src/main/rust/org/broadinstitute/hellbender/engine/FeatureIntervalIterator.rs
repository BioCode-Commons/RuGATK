//! Interval-by-interval feature iteration, corresponding to FeatureIntervalIterator.java.
#![allow(non_snake_case)]
use crate::{
    genome_loc::GenomeLoc,
    reference_types::{pending, text, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::VariantWalker,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

fn featureIsNovel(previous: Option<&SimpleInterval>, feature: &SimpleInterval) -> bool {
    previous.is_none_or(|before| !before.overlaps(Some(feature)))
}

fn location(env: &mut JNIEnv, record: &JObject) -> HtsResult<SimpleInterval> {
    let contig = text(env, record, "getContig")?;
    let start = env.call_method(record, "getStart", "()I", &[])?.i()?;
    let stop = env.call_method(record, "getEnd", "()I", &[])?.i()?;
    SimpleInterval::new(Some(&contig), start, stop)
        .map_err(|e| crate::reference_types::Failure(3, e.to_string()))
}
pub(crate) fn consume(
    env: &mut JNIEnv,
    iterator: &JObject,
    previous: Option<&SimpleInterval>,
    walker: &mut impl VariantWalker,
    pipeline: &crate::variant_walker_base::VariantWalkerBase,
) -> HtsResult<()> {
    let result = (|| {
        while env.call_method(iterator, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let record = env
                    .call_method(iterator, "next", "()Ljava/lang/Object;", &[])?
                    .l()?;
                let original = if previous.is_some() {
                    Some(location(env, &record)?)
                } else {
                    None
                };
                if original
                    .as_ref()
                    .is_some_and(|feature| !featureIsNovel(previous, feature))
                {
                    return Ok(());
                }
                if let Some(variant) = pipeline.getTransformedVariantStream(env, record)? {
                    let interval = match original {
                        Some(coordinates) if pipeline.preserves_record() => coordinates,
                        _ => location(env, &variant)?,
                    };
                    walker.apply(env, &variant, &interval)?;
                }
                Ok(())
            })?;
        }
        Ok(())
    })()
    .map_err(|failure| pending(env, failure));
    let closed = env
        .call_method(iterator, "close", "()V", &[])
        .map(|_| ())
        .map_err(|e| pending(env, e.into()));
    result.and(closed)
}

pub(crate) fn queryNextInterval(
    env: &mut JNIEnv,
    reader: &JObject,
    dict: &JObject,
    intervals: &[GenomeLoc],
    walker: &mut impl VariantWalker,
    pipeline: &crate::variant_walker_base::VariantWalkerBase,
) -> HtsResult<()> {
    let mut previous = None;
    for interval in intervals {
        let current = env.with_local_frame(16, |env| -> HtsResult<SimpleInterval> {
            let sequence = env
                .call_method(
                    dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[interval.index.into()],
                )?
                .l()?;
            let contig = JString::from(
                env.call_method(sequence, "getSequenceName", "()Ljava/lang/String;", &[])?
                    .l()?,
            );
            let name: String = env.get_string(&contig)?.into();
            let query = env
                .call_method(
                    reader,
                    "query",
                    if walker.useFeatureCodec() {
                        "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;"
                    } else {
                        "(Ljava/lang/String;II)Lhtsjdk/samtools/util/CloseableIterator;"
                    },
                    &[
                        (&contig).into(),
                        interval.start.into(),
                        interval.stop.into(),
                    ],
                )?
                .l()?;
            consume(env, &query, previous.as_ref(), walker, pipeline)?;
            SimpleInterval::new(Some(&name), interval.start, interval.stop)
                .map_err(|e| crate::reference_types::Failure(3, e.to_string()))
        })?;
        previous = Some(current);
    }
    Ok(())
}
