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

pub(crate) fn consume(
    env: &mut JNIEnv,
    iterator: &JObject,
    previous: Option<&SimpleInterval>,
    walker: &mut impl VariantWalker,
) -> HtsResult<()> {
    let result = (|| {
        while env.call_method(iterator, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let record = env
                    .call_method(iterator, "next", "()Ljava/lang/Object;", &[])?
                    .l()?;
                let contig = text(env, &record, "getContig")?;
                let start = env.call_method(&record, "getStart", "()I", &[])?.i()?;
                let stop = env.call_method(&record, "getEnd", "()I", &[])?.i()?;
                let interval = SimpleInterval::new(Some(&contig), start, stop)
                    .map_err(|e| crate::reference_types::Failure(3, e.to_string()))?;
                if featureIsNovel(previous, &interval) {
                    walker.apply(env, &record, &interval)?;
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
                    "(Ljava/lang/String;II)Lhtsjdk/samtools/util/CloseableIterator;",
                    &[
                        (&contig).into(),
                        interval.start.into(),
                        interval.stop.into(),
                    ],
                )?
                .l()?;
            consume(env, &query, previous.as_ref(), walker)?;
            SimpleInterval::new(Some(&name), interval.start, interval.stop)
                .map_err(|e| crate::reference_types::Failure(3, e.to_string()))
        })?;
        previous = Some(current);
    }
    Ok(())
}
