//! Read-bearing portion of an assembly region. The records remain owned by HTSJDK.
#![allow(non_snake_case)]
use crate::{
    alignment_and_reference_context::AlignmentData,
    instance_method::invoke,
    interval_utils::trimIntervalToContig,
    positional_downsampler::commonToString,
    read_constants::{UNSET_CONTIG, UNSET_POSITION},
    reference_types::{dictionary, get_sequences, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JObject, JString},
    JNIEnv,
};
use std::borrow::Cow;

fn invalid(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}

// SAMRecordToGATKReadAdapter.isUnmapped checks the flag, reference and start
// in this order. Reuse the same getters for getContig and getStart within a
// single validation only. Reads may be clipped or modified between calls.
fn withMappedPosition<T>(
    env: &mut JNIEnv,
    read: &JObject,
    mapped: impl FnOnce(&mut JNIEnv, Cow<'_, str>, i32) -> HtsResult<T>,
) -> HtsResult<Option<T>> {
    if invoke!(env, read, "getReadUnmappedFlag", "()Z", &[])?.z()? {
        return Ok(None);
    }
    let name = invoke!(env, read, "getReferenceName", "()Ljava/lang/String;", &[])?.l()?;
    let name = env.auto_local(JString::from(name));
    if name.is_null() {
        return Ok(None);
    }
    let value = env.get_string(&name)?;
    if value.to_bytes() == UNSET_CONTIG.as_bytes() {
        return Ok(None);
    }
    let pos = start(env, read)?;
    if pos == UNSET_POSITION {
        return Ok(None);
    }
    mapped(env, (&value).into(), pos).map(Some)
}

pub(crate) fn contig(env: &mut JNIEnv, read: &JObject) -> HtsResult<Option<String>> {
    withMappedPosition(env, read, |_, name, _| Ok(name.into_owned()))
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
    hardClippedPileupReads: Vec<GlobalRef>,
    finalized: bool,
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
            hardClippedPileupReads: Vec::new(),
            finalized: false,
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
    /// Borrow the original SAM handles only while the region is immutable.
    pub(crate) fn readsSlice(&self) -> &[GlobalRef] {
        &self.reads
    }
    pub fn getHardClippedPileupReads(&self) -> Vec<GlobalRef> {
        self.hardClippedPileupReads.clone()
    }
    pub fn isFinalized(&self) -> bool {
        self.finalized
    }
    pub fn setFinalized(&mut self, value: bool) {
        self.finalized = value
    }
    pub fn clearReads(&mut self) {
        self.reads.clear();
        self.hardClippedPileupReads.clear();
    }
    /// Remove by SAMRecord equality as in SAMRecordToGATKReadAdapter.
    /// The annotation pileup has a separate lifetime and is not filtered.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn removeAll(&mut self, env: &mut JNIEnv, readsToRemove: &JObject) -> HtsResult<()> {
        let mut failure = None;
        self.reads.retain(|read| {
            if failure.is_some() {
                return true;
            }
            let mut contains = || -> HtsResult<bool> {
                Ok(invoke!(
                    env,
                    readsToRemove,
                    "contains",
                    "(Ljava/lang/Object;)Z",
                    &[read.as_obj().into()]
                )?
                .z()?)
            };
            match contains() {
                Ok(found) => !found,
                Err(e) => {
                    failure = Some(e);
                    true
                }
            }
        });
        failure.map_or(Ok(()), Err)
    }
    pub fn addHardClippedPileupReads(
        &mut self,
        env: &mut JNIEnv,
        reads: Vec<GlobalRef>,
    ) -> HtsResult<()> {
        for read in reads {
            env.with_local_frame(16, |env| {
                Self::addToReadCollectionAndValidate(
                    &self.paddedSpan,
                    &mut self.hardClippedPileupReads,
                    env,
                    read,
                )
            })?;
        }
        Ok(())
    }
    pub fn size(&self) -> usize {
        self.reads.len()
    }
    pub(crate) fn overlaps(&self, env: &mut JNIEnv, read: &JObject) -> HtsResult<bool> {
        let span = &self.paddedSpan;
        Ok(withMappedPosition(env, read, |env, name, pos| {
            Ok(name == span.getContig()
                && span.getStart() <= end(env, read)?
                && pos <= span.getEnd())
        })?.unwrap_or(false))
    }
    pub fn add(&mut self, env: &mut JNIEnv, read: GlobalRef) -> HtsResult<()> {
        env.with_local_frame(16, |env| {
            Self::addToReadCollectionAndValidate(&self.paddedSpan, &mut self.reads, env, read)
        })
    }
    fn addToReadCollectionAndValidate(
        paddedSpan: &SimpleInterval,
        reads: &mut Vec<GlobalRef>,
        env: &mut JNIEnv,
        read: GlobalRef,
    ) -> HtsResult<()> {
        let r = read.as_obj();
        if r.is_null() {
            return Err(invalid("Read cannot be null"));
        }
        let loc = withMappedPosition(env, r, |env, name, pos| {
            Ok(SimpleInterval::new(Some(name.as_ref()), pos, end(env, r)?))
        })?
            .unwrap_or_else(|| SimpleInterval::new(None, UNSET_POSITION, UNSET_POSITION))
            .map_err(|e| Failure(3, e.to_string()))?;
        if !paddedSpan.overlaps(Some(&loc)) {
            return Err(invalid(format!(
                "Read location {loc} doesn't overlap with active region padded span {}",
                paddedSpan
            )));
        }
        if let Some(prev) = reads.last() {
            let last = prev.as_obj();
            let previous = withMappedPosition(env, last, |_, name, pos| {
                Ok((name == loc.getContig(), pos))
            })?;
            let Some((true, prev_pos)) = previous else {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion not on the same contig as other reads: lastRead {} attempting to add {}",commonToString(env,last)?,commonToString(env,r)?)));
            };
            let pos = loc.getStart();
            if pos < prev_pos {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion out of order w.r.t. other reads: lastRead {} at {prev_pos} attempting to add {} at {pos}",commonToString(env,last)?,commonToString(env,r)?)));
            }
        }
        reads.push(read);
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
    pub(crate) fn paddedReferenceInterval(
        &self,
        env: &mut JNIEnv,
        reference: &dyn crate::reference_data_source::ReferenceDataSource,
        padding: i32,
    ) -> HtsResult<SimpleInterval> {
        env.with_local_frame(16,|env|->HtsResult<_>{
      if padding<0{return Err(invalid(format!("padding must be a positive integer but got {padding}")))}
      let name=self.paddedSpan.getContig();
      let dict=reference.getSequenceDictionary(env)?;
      let key=env.new_string(name)?;
      let sequence=invoke!(env,&dict,"getSequence","(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",&[(&key).into()])?.l()?;
      if sequence.is_null(){
         let names:Vec<_>=get_sequences(env,&dict)?.into_iter().map(|s|s.0).collect();
         return Err(Failure(2,format!("Contig: {name} not found in reference dictionary.\nPlease check that you are using a compatible reference for your data.\nReference Contigs: [{}]",names.join(", "))))
      }
      let len=invoke!(env,&sequence,"getSequenceLength","()I",&[])?.i()?;
      SimpleInterval::new(Some(name),self.paddedSpan.getStart().wrapping_sub(padding).max(1),self.paddedSpan.getEnd().wrapping_add(padding).min(len)).map_err(|e|Failure(3,e.to_string()))
     })
    }
    pub fn getAssemblyRegionReferenceWithPadding(
        &self,
        env: &mut JNIEnv,
        reference: &mut dyn crate::reference_data_source::ReferenceDataSource,
        padding: i32,
    ) -> HtsResult<Vec<u8>> {
        let span = self.paddedReferenceInterval(env, reference, padding)?;
        let bases = crate::reference_data_source::prefetchBases(env, reference, &span)?;
        let bases = env.auto_local(bases);
        Ok(env.convert_byte_array(&*bases)?)
    }
}

impl<A, R> AssemblyRegion<A, R> {
    pub fn trim(&self, env: &mut JNIEnv, span: &SimpleInterval, padding: i32) -> HtsResult<Self> {
        if padding < 0 {
            return Err(invalid("the padding size must be 0 or greater"));
        }
        let length = env.with_local_frame(8, |env| -> HtsResult<Option<i32>> {
            let dict = dictionary(env, self.getHeader())?;
            let name = env.new_string(span.getContig())?;
            let seq = invoke!(
                env,
                &dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&name).into()]
            )?
            .l()?;
            if seq.is_null() {
                Ok(None)
            } else {
                Ok(Some(
                    invoke!(env, &seq, "getSequenceLength", "()I", &[])?.i()?,
                ))
            }
        })?;
        let padded = crate::simple_interval::with_dictionary::expandWithinContig(
            span,
            padding,
            Some(&|_| length),
        )
        .map_err(|e| Failure(3, e.to_string()))?
        .ok_or_else(|| invalid("Active region padded span cannot be null"))?;
        self.trimWithPaddedSpan(env, span, &padded)
    }

    pub fn trimWithPaddedSpan(
        &self,
        env: &mut JNIEnv,
        span: &SimpleInterval,
        paddedSpan: &SimpleInterval,
    ) -> HtsResult<Self> {
        use crate::{
            clipping_op::{copyClippedRecord, leadingHardClip},
            locus_iterator_by_state::LocusRead,
            read_clipper::hardClipToRegion,
            read_coordinate_comparator::ReadCoordinateComparator,
            sam_record_read::{Methods, ReadData},
        };
        if !paddedSpan.contains(Some(span)) {
            return Err(invalid(
                "The requested padded span must fully contain the requested span",
            ));
        }
        let active = self
            .getSpan()
            .intersect(Some(span))
            .map_err(|e| Failure(3, e.to_string()))?;
        let padded = self
            .getPaddedSpan()
            .intersect(Some(paddedSpan))
            .map_err(|e| Failure(3, e.to_string()))?;
        let (left, right) = (padded.getStart(), padded.getEnd());
        let header = self.getHeader();
        let mut result = Self::withPaddedSpan(env, active, padded, self.isActive(), header)?;
        let comparator = ReadCoordinateComparator::new(env, header)?;
        let mut kept = Vec::with_capacity(self.reads.len());
        let mut methods = None;
        for original in &self.reads {
            let retained = env.with_local_frame(64, |env| -> HtsResult<Option<GlobalRef>> {
                let record = original.as_obj();
                let first = start(env, record)?;
                let last = end(env, record)?;
                // A disjoint read becomes an empty read and fails the stream filter.
                if first > right || last < left {
                    return Ok(None);
                }
                let clipped = if first >= left && last <= right {
                    // The unclipped path preserves the same SAMRecord, including its tags.
                    original.clone()
                } else {
                    let methods = match &methods {
                        Some(existing) => existing,
                        None => methods.insert(Methods::new(env)?),
                    };
                    let obj = env.new_local_ref(record)?;
                    let mut data = ReadData::new(env, methods, obj)?;
                    let Some(mut read) = LocusRead::fromRecord::<true>(&mut data, header)? else {
                        return Ok(None);
                    };
                    let initial = leadingHardClip(&read);
                    hardClipToRegion(&mut read, left, right)?;
                    if read.bases.is_empty() {
                        return Ok(None);
                    }
                    copyClippedRecord(env, methods, record, &read, initial)?
                };
                if invoke!(env, clipped.as_obj(), "getReadLength", "()I", &[])?.i()? == 0
                    || !result.overlaps(env, clipped.as_obj())?
                {
                    return Ok(None);
                }
                Ok(Some(clipped))
            })?;
            if let Some(r) = retained {
                kept.push(r);
            }
        }
        // Distinct reads with equal comparator keys retain encounter order.
        let mut error = None;
        kept.sort_by(|a, b| {
            if error.is_some() {
                return std::cmp::Ordering::Equal;
            }
            match env.with_local_frame(32, |env| comparator.compare(env, a.as_obj(), b.as_obj())) {
                Ok(n) => n.cmp(&0),
                Err(e) => {
                    error = Some(e);
                    std::cmp::Ordering::Equal
                }
            }
        });
        if let Some(e) = error {
            return Err(e);
        }
        for r in kept {
            result.add(env, r)?;
        }
        Ok(result)
    }
}
