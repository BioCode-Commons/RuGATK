//! Open an optimized interval query followed by a separate unmapped query, never both at once.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    interval_utils::{convertSimpleIntervalToQueryInterval, intervalIsOnDictionaryContig},
    read_filtering_iterator::ReadIterator,
    reference_types::{dictionary, Failure, HtsResult},
    simple_interval::SimpleInterval,
    traversal_parameters::TraversalParameters,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
const CLASS: &str = "org.broadinstitute.hellbender.utils.iterators.SamReaderQueryingIterator";

/// The data source can supply traversal bounds directly without creating a second
/// list of intervals. A merged header can contain contigs absent from this reader.
pub(crate) fn prepareQueryIntervals<'j, 'a>(
    env: &mut JNIEnv<'j>,
    reader: &JObject,
    raw: impl ExactSizeIterator<Item = (&'a str, i32, i32)>,
    merged: bool,
) -> HtsResult<Option<JObject<'j>>> {
    if raw.len() == 0 {
        return Ok(None);
    }
    let header = invoke!(
        env,
        reader,
        "getFileHeader",
        "()Lhtsjdk/samtools/SAMFileHeader;",
        &[]
    )?
    .l()?;
    let header = env.auto_local(header);
    let dict = dictionary(env, &header)?;
    let dict = env.auto_local(dict);
    let mut kept = Vec::new();
    let raw = if merged {
        for (name, start, end) in raw {
            let contig = env.new_string(name)?;
            let contig = env.auto_local(contig);
            if intervalIsOnDictionaryContig(env, &dict, &contig, end)? {
                kept.push((name, start, end));
            }
        }
        if kept.is_empty() {
            return Ok(None);
        }
        None
    } else {
        Some(raw)
    };
    let count = raw.as_ref().map_or(kept.len(), ExactSizeIterator::len);
    if count >= 1000 {
        crate::logging_utils::log(env, CLASS, "debug", "Preparing intervals for traversal")?;
    }
    let arr = env.new_object_array(
        count as i32,
        "htsjdk/samtools/QueryInterval",
        JObject::null(),
    )?;
    let arr = env.auto_local(arr);
    for (i, (name, start, end)) in raw.into_iter().flatten().chain(kept).enumerate() {
        let name = env.new_string(name)?;
        let name = env.auto_local(name);
        let interval = convertSimpleIntervalToQueryInterval(env, &dict, &name, start, end)?;
        let interval = env.auto_local(interval);
        env.set_object_array_element(&arr, i as i32, &interval)?;
    }
    let optimized = env
        .call_static_method(
            "htsjdk/samtools/QueryInterval",
            "optimizeIntervals",
            "([Lhtsjdk/samtools/QueryInterval;)[Lhtsjdk/samtools/QueryInterval;",
            &[(&*arr).into()],
        )?
        .l()?;
    Ok(Some(optimized))
}
pub struct SamReaderQueryingIterator {
    reader: GlobalRef,
    queryIntervals: Option<GlobalRef>,
    queryUnmapped: bool,
    currentIterator: Option<GlobalRef>,
    nextRecord: Option<GlobalRef>,
    intervalQueryPerformed: bool,
    unmappedQueryPerformed: bool,
}
impl SamReaderQueryingIterator {
    pub fn new(
        env: &mut JNIEnv,
        reader: &JObject,
        intervals: Option<&[SimpleInterval]>,
        queryUnmapped: bool,
    ) -> HtsResult<Self> {
        if reader.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        let raw = intervals
            .unwrap_or_default()
            .iter()
            .map(|i| (i.getContig(), i.getStart(), i.getEnd()));
        let queryIntervals = prepareQueryIntervals(env, reader, raw, false)?
            .map(|o| {
                let o = env.auto_local(o);
                env.new_global_ref(&o)
            })
            .transpose()?;
        let mut it = Self {
            reader: env.new_global_ref(reader)?,
            queryIntervals,
            queryUnmapped,
            currentIterator: None,
            nextRecord: None,
            intervalQueryPerformed: false,
            unmappedQueryPerformed: false,
        };
        it.loadNextIterator(env)?;
        it.nextRecord = it.loadNextRecord(env)?;
        Ok(it)
    }
    pub fn fromTraversal(
        env: &mut JNIEnv,
        reader: &JObject,
        params: &TraversalParameters,
    ) -> HtsResult<Self> {
        Self::new(
            env,
            reader,
            Some(params.getIntervalsForTraversal()),
            params.traverseUnmappedReads(),
        )
    }
    fn loadNextIterator(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.close(env)?;
        let next = if let Some(query) = self
            .queryIntervals
            .as_ref()
            .filter(|_| !self.intervalQueryPerformed)
        {
            self.intervalQueryPerformed = true;
            invoke!(
                env,
                self.reader.as_obj(),
                "queryOverlapping",
                "([Lhtsjdk/samtools/QueryInterval;)Lhtsjdk/samtools/SAMRecordIterator;",
                &[query.as_obj().into()]
            )?
            .l()?
        } else if self.queryUnmapped && !self.unmappedQueryPerformed {
            self.unmappedQueryPerformed = true;
            invoke!(
                env,
                self.reader.as_obj(),
                "queryUnmapped",
                "()Lhtsjdk/samtools/SAMRecordIterator;",
                &[]
            )?
            .l()?
        } else {
            self.currentIterator = None;
            return Ok(());
        };
        let next = env.auto_local(next);
        self.currentIterator = Some(env.new_global_ref(&next)?);
        Ok(())
    }
    fn loadNextRecord(&mut self, env: &mut JNIEnv) -> HtsResult<Option<GlobalRef>> {
        while let Some(current) = &mut self.currentIterator {
            if current.hasNext(env)? {
                return current.next(env).map(Some);
            }
            self.loadNextIterator(env)?;
        }
        Ok(None)
    }
    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        if let Some(current) = &self.currentIterator {
            invoke!(env, current.as_obj(), "close", "()V", &[])?;
        }
        Ok(())
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}
impl ReadIterator for SamReaderQueryingIterator {
    fn hasNext(&mut self, _env: &mut JNIEnv) -> HtsResult<bool> {
        Ok(self.nextRecord.is_some())
    }
    fn next(&mut self, env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        if self.nextRecord.is_none() {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: Iterator is exhausted".into(),
            ));
        }
        let next = self.loadNextRecord(env)?;
        Ok(std::mem::replace(&mut self.nextRecord, next).expect("prefetched record"))
    }
}
