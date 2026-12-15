//! Interval-by-interval feature iteration, corresponding to FeatureIntervalIterator.java.
#![allow(non_snake_case)]
use crate::{
    genome_loc::GenomeLoc,
    reference_types::{pending, Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::VariantWalker,
};
use jni::{
    objects::{JClass, JMethodID, JObject, JString},
    signature::{Primitive, ReturnType},
    JNIEnv,
};

fn featureIsNovel(previous: Option<&SimpleInterval>, feature: &SimpleInterval) -> bool {
    previous.is_none_or(|before| !before.overlaps(Some(feature)))
}

/// Keep the declaring class alive in the traversal's outer JNI frame.
/// An interval query can open many iterators in nested local frames.
pub(crate) struct IteratorMethods<'j> {
    locatable: JClass<'j>,
    has_next: JMethodID,
    next: JMethodID,
    contig: JMethodID,
    start: JMethodID,
    end: JMethodID,
}

impl<'j> IteratorMethods<'j> {
    pub(crate) fn new(env: &mut JNIEnv<'j>) -> HtsResult<Self> {
        let locatable = env.find_class("htsjdk/samtools/util/Locatable")?;
        Ok(Self {
            has_next: env.get_method_id("java/util/Iterator", "hasNext", "()Z")?,
            next: env.get_method_id("java/util/Iterator", "next", "()Ljava/lang/Object;")?,
            contig: env.get_method_id(&locatable, "getContig", "()Ljava/lang/String;")?,
            start: env.get_method_id(&locatable, "getStart", "()I")?,
            end: env.get_method_id(&locatable, "getEnd", "()I")?,
            locatable,
        })
    }

    fn location(&self, env: &mut JNIEnv, record: &JObject) -> HtsResult<SimpleInterval> {
        if record.is_null() || !env.is_instance_of(record, &self.locatable)? {
            return Err(Failure(3, "Expected an HTSJDK Locatable feature".into()));
        }
        // SAFETY: the receiver implements Locatable. The zero-argument method
        // descriptors above specify String, int and int in this order.
        let (contig, start, end) = unsafe {
            let name = env.call_method_unchecked(record, self.contig, ReturnType::Object, &[])?.l()?;
            let contig: String = env.get_string(&JString::from(name))?.into();
            let int = ReturnType::Primitive(Primitive::Int);
            let start = env.call_method_unchecked(record, self.start, int.clone(), &[])?.i()?;
            let end = env.call_method_unchecked(record, self.end, int, &[])?.i()?;
            (contig, start, end)
        };
        SimpleInterval::new(Some(&contig), start, end).map_err(|e| Failure(3, e.to_string()))
    }
}

pub(crate) fn consume(
    env: &mut JNIEnv,
    iterator: &JObject,
    previous: Option<&SimpleInterval>,
    walker: &mut impl VariantWalker,
    pipeline: &crate::variant_walker_base::VariantWalkerBase,
    methods: &IteratorMethods,
) -> HtsResult<()> {
    let result = (|| {
        if iterator.is_null() || !env.is_instance_of(iterator, "java/util/Iterator")? {
            return Err(Failure(3, "Expected an HTSJDK feature iterator".into()));
        }
        // SAFETY: the iterator implements Iterator.hasNext()Z and next()Object.
        while unsafe {
            env.call_method_unchecked(iterator, methods.has_next, ReturnType::Primitive(Primitive::Boolean), &[])?
        }.z()? {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let record = unsafe {
                    env.call_method_unchecked(iterator, methods.next, ReturnType::Object, &[])?
                }.l()?;
                let original = if previous.is_some() {
                    Some(methods.location(env, &record)?)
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
                        _ => methods.location(env, &variant)?,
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
    let methods = IteratorMethods::new(env)?;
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
                    "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
                    &[
                        (&contig).into(),
                        interval.start.into(),
                        interval.stop.into(),
                    ],
                )?
                .l()?;
            consume(env, &query, previous.as_ref(), walker, pipeline, &methods)?;
            SimpleInterval::new(Some(&name), interval.start, interval.stop)
                .map_err(|e| crate::reference_types::Failure(3, e.to_string()))
        })?;
        previous = Some(current);
    }
    Ok(())
}
