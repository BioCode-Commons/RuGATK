//! Read-bearing portion of an assembly region. The records remain owned by HTSJDK.
#![allow(non_snake_case)]
use crate::{
    alignment_and_reference_context::AlignmentData,
    instance_method::invoke,
    interval_utils::trimIntervalToContig,
    positional_downsampler::commonToString,
    read_utils::readHasNoAssignedPosition,
    reference_types::{dictionary, get_sequences, text, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

fn invalid(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}

pub(crate) fn contig(env: &mut JNIEnv, read: &JObject) -> HtsResult<Option<String>> {
    if invoke!(env, read, "getReadUnmappedFlag", "()Z", &[])?.z()?
        || readHasNoAssignedPosition(env, read)?
    {
        return Ok(None);
    }
    text(env, read, "getReferenceName").map(Some)
}
pub(crate) fn start(env: &mut JNIEnv, read: &JObject) -> HtsResult<i32> {
    Ok(invoke!(env, read, "getAlignmentStart", "()I", &[])?.i()?)
}
fn end(env: &mut JNIEnv, read: &JObject) -> HtsResult<i32> {
    Ok(invoke!(env, read, "getAlignmentEnd", "()I", &[])?.i()?)
}

pub struct AssemblyRegion<A = SimpleInterval, R = SimpleInterval> {
    alignmentData: Vec<AlignmentData<A, R>>,
    header: GlobalRef,
    activeSpan: SimpleInterval,
    paddedSpan: SimpleInterval,
    isActive: bool,
    reads: Vec<GlobalRef>,
}
impl AssemblyRegion {
    pub fn new(
        env: &mut JNIEnv,
        activeSpan: SimpleInterval,
        isActive: bool,
        padding: i32,
        header: &JObject,
    ) -> HtsResult<Self> {
        Self::newWithContexts(env, activeSpan, isActive, padding, header)
    }
}
impl<A, R> AssemblyRegion<A, R> {
    pub fn getAlignmentData(&self) -> &[AlignmentData<A, R>] {
        &self.alignmentData
    }
    pub fn addAllAlignmentData(&mut self, data: impl IntoIterator<Item = AlignmentData<A, R>>) {
        self.alignmentData.extend(data);
    }
    pub fn newWithContexts(
        env: &mut JNIEnv,
        activeSpan: SimpleInterval,
        isActive: bool,
        padding: i32,
        header: &JObject,
    ) -> HtsResult<Self> {
        let paddedSpan = Self::makePaddedSpan(env, &activeSpan, padding, header)?;
        Self::withPaddedSpan(env, activeSpan, paddedSpan, isActive, header)
    }
    fn makePaddedSpan(
        env: &mut JNIEnv,
        span: &SimpleInterval,
        padding: i32,
        header: &JObject,
    ) -> HtsResult<SimpleInterval> {
        env.with_local_frame(12, |env| {
            let name = span.getContig();
            let key = env.new_string(name)?;
            let seq = invoke!(
                env,
                header,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&key).into()]
            )?
            .l()?;
            if seq.is_null() {
                let dict = dictionary(env, header)?;
                let names: Vec<_> = get_sequences(env, &dict)?
                    .into_iter()
                    .map(|s| s.0)
                    .collect();
                return Err(Failure(
                    2,
                    format!(
                        "Contig {name} not present in the sequence dictionary [{}]\n",
                        names.join(", ")
                    ),
                ));
            }
            let len = invoke!(env, &seq, "getSequenceLength", "()I", &[])?.i()?;
            trimIntervalToContig(
                Some(name),
                span.getStart().wrapping_sub(padding),
                span.getEnd().wrapping_add(padding),
                len,
            )
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| invalid("Null object is not allowed here."))
        })
    }
    pub fn withPaddedSpan(
        env: &mut JNIEnv,
        activeSpan: SimpleInterval,
        paddedSpan: SimpleInterval,
        isActive: bool,
        header: &JObject,
    ) -> HtsResult<Self> {
        if header.is_null() {
            return Err(invalid("Null object is not allowed here."));
        }
        if !paddedSpan.contains(Some(&activeSpan)) {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Padded span must contain active span.".into(),
            ));
        }
        Ok(Self {
            header: env.new_global_ref(header)?,
            activeSpan,
            paddedSpan,
            isActive,
            reads: Vec::new(),
            alignmentData: Vec::new(),
        })
    }
    pub fn getHeader(&self) -> &JObject<'_> {
        self.header.as_obj()
    }
    pub fn isActive(&self) -> bool {
        self.isActive
    }
    pub fn getPaddedSpan(&self) -> &SimpleInterval {
        &self.paddedSpan
    }
    pub fn getSpan(&self) -> &SimpleInterval {
        &self.activeSpan
    }
    pub fn getReads(&self) -> Vec<GlobalRef> {
        self.reads.clone()
    }
    pub fn size(&self) -> usize {
        self.reads.len()
    }
    pub(crate) fn overlaps(&self, env: &mut JNIEnv, read: &JObject) -> HtsResult<bool> {
        let span = &self.paddedSpan;
        Ok(contig(env, read)?.as_deref() == Some(span.getContig())
            && span.getStart() <= end(env, read)?
            && start(env, read)? <= span.getEnd())
    }
    pub fn add(&mut self, env: &mut JNIEnv, read: GlobalRef) -> HtsResult<()> {
        env.with_local_frame(16, |env| self.addToReadCollectionAndValidate(env, read))
    }
    fn addToReadCollectionAndValidate(
        &mut self,
        env: &mut JNIEnv,
        read: GlobalRef,
    ) -> HtsResult<()> {
        let r = read.as_obj();
        if r.is_null() {
            return Err(invalid("Read cannot be null"));
        }
        let name = contig(env, r)?;
        let (pos, stop) = if name.is_some() {
            (start(env, r)?, end(env, r)?)
        } else {
            (0, 0)
        };
        let loc = SimpleInterval::new(name.as_deref(), pos, stop)
            .map_err(|e| Failure(3, e.to_string()))?;
        if !self.paddedSpan.overlaps(Some(&loc)) {
            return Err(invalid(format!(
                "Read location {loc} doesn't overlap with active region padded span {}",
                self.paddedSpan
            )));
        }
        if let Some(prev) = self.reads.last() {
            let last = prev.as_obj();
            if contig(env, last)? != name {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion not on the same contig as other reads: lastRead {} attempting to add {}",commonToString(env,last)?,commonToString(env,r)?)));
            }
            let prev_pos = start(env, last)?;
            if pos < prev_pos {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion out of order w.r.t. other reads: lastRead {} at {prev_pos} attempting to add {} at {pos}",commonToString(env,last)?,commonToString(env,r)?)));
            }
        }
        self.reads.push(read);
        Ok(())
    }
}

impl<A, R> AssemblyRegion<A, R> {
    pub fn getAssemblyRegionReference(
        &self,
        env: &mut JNIEnv,
        reference: &mut dyn crate::reference_data_source::ReferenceDataSource,
    ) -> HtsResult<Vec<u8>> {
        let bases = crate::reference_data_source::prefetchBases(env, reference, &self.paddedSpan)?;
        let bases = env.auto_local(bases);
        Ok(env.convert_byte_array(&*bases)?)
    }
}
