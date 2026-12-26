//! Lazy reference windows. Only getBases() populates the cache, and every
//! successful setWindow invalidates it, even when the bounds are unchanged.
#![allow(non_snake_case)]
use crate::{
    byte_array_iterator::ByteArrayIterator,
    reference_data_source::{prefetchBases, ReferenceDataSource},
    reference_types::{Failure, HtsResult},
    simple_interval::{IntervalError, SimpleInterval},
};
use jni::{
    objects::{AutoLocal, JByteArray, JObject, JString},
    JNIEnv,
};

#[derive(Default)]
pub struct ReferenceContext<'a, 'j> {
    dataSource: Option<&'a mut dyn ReferenceDataSource>,
    interval: Option<SimpleInterval>,
    window: Option<SimpleInterval>,
    cachedSequence: Option<AutoLocal<'j, JByteArray<'j>>>,
    traversalLength: Option<&'a std::cell::RefCell<Option<(String, i32)>>>,
}
fn interval_error(e: IntervalError) -> Failure {
    Failure(3, e.to_string())
}
fn invalid(message: impl AsRef<str>) -> Failure {
    Failure(
        3,
        format!("java.lang.IllegalArgumentException: {}", message.as_ref()),
    )
}
fn missing(name: &str) -> Failure {
    Failure(3, format!("java.lang.NullPointerException: {name} is null"))
}
fn window_error(message: &str, line: i32) -> Failure {
    let error = crate::gatk_exception::GATKException::new(message.to_owned()).into_failure();
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.engine.ReferenceContext",
        "setWindow",
        "ReferenceContext.java",
        line,
    )
    .native(error)
}
fn trimToContigStart(start: i32) -> i32 {
    start.max(1)
}
fn calculateWindowStart(locus: &SimpleInterval, leading: i32) -> i32 {
    trimToContigStart(locus.getStart().wrapping_sub(leading))
}

impl<'a, 'j> ReferenceContext<'a, 'j> {
    pub fn new(
        dataSource: Option<&'a mut dyn ReferenceDataSource>,
        interval: Option<SimpleInterval>,
    ) -> Self {
        Self {
            dataSource,
            window: interval.clone(),
            interval,
            cachedSequence: None,
            traversalLength: None,
        }
    }

    /// Only the file-backed CLI traversal owns a fixed, read-only dictionary.
    /// The slot belongs to that traversal and stores no Java references.
    pub(crate) fn useTraversalLength(
        &mut self,
        slot: &'a std::cell::RefCell<Option<(String, i32)>>,
    ) {
        self.traversalLength = Some(slot);
    }

    pub fn windowed(
        env: &mut JNIEnv,
        dataSource: Option<&'a mut dyn ReferenceDataSource>,
        interval: Option<SimpleInterval>,
        leading: i32,
        trailing: i32,
    ) -> HtsResult<Self> {
        let mut ctx = Self::new(dataSource, interval);
        ctx.setWindow(env, leading, trailing)?;
        Ok(ctx)
    }
    pub fn fromContext<'b>(
        env: &mut JNIEnv,
        other: &'b mut ReferenceContext<'a, '_>,
        interval: Option<SimpleInterval>,
    ) -> HtsResult<ReferenceContext<'b, 'j>> {
        let leading = other.numWindowLeadingBases();
        let trailing = other.numWindowTrailingBases();
        let src = other
            .dataSource
            .as_mut()
            .map(|src| &mut **src as &mut dyn ReferenceDataSource);
        ReferenceContext::windowed(env, src, interval, leading, trailing)
    }

    pub fn withWindow(
        env: &mut JNIEnv,
        dataSource: Option<&'a mut dyn ReferenceDataSource>,
        interval: Option<SimpleInterval>,
        window: Option<&SimpleInterval>,
    ) -> HtsResult<Self> {
        let mut ctx = Self::new(dataSource, interval);
        if let Some(w) = window {
            let loc = ctx.interval.as_ref().ok_or_else(|| {
                invalid(format!(
                    "if interval is null then window must be null too but was {w}"
                ))
            })?;
            if !w.contains(Some(loc)) {
                return Err(invalid(format!(
                    "window {w} does not contain the interval {loc}"
                )));
            }
            ctx.window = Some(ctx.trimmed(env, w, 0, 0)?);
        }
        Ok(ctx)
    }
    fn locus(&self) -> HtsResult<&SimpleInterval> {
        self.interval.as_ref().ok_or_else(|| missing("interval"))
    }
    pub fn getContig(&self) -> HtsResult<&str> {
        Ok(self.locus()?.getContig())
    }
    pub fn getStart(&self) -> HtsResult<i32> {
        Ok(self.locus()?.getStart())
    }
    pub fn getEnd(&self) -> HtsResult<i32> {
        Ok(self.locus()?.getEnd())
    }
    pub fn getInterval(&self) -> Option<&SimpleInterval> {
        self.interval.as_ref()
    }
    pub fn getWindow(&self) -> Option<&SimpleInterval> {
        self.window.as_ref()
    }
    pub fn hasBackingDataSource(&self) -> bool {
        self.dataSource.is_some()
    }
    fn sequence<'e>(&self, env: &mut JNIEnv<'e>, contig: &str) -> HtsResult<JObject<'e>> {
        let src = self
            .dataSource
            .as_ref()
            .ok_or_else(|| missing("dataSource"))?;
        let dictionary = src.getSequenceDictionary(env)?;
        let dict = env.auto_local(dictionary);
        let name = env.auto_local(env.new_string(contig)?);
        Ok(env
            .call_method(
                &dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[(&*name).into()],
            )?
            .l()?)
    }
    pub fn getSequenceRecord<'e>(&self, env: &mut JNIEnv<'e>) -> HtsResult<JObject<'e>> {
        if self.hasBackingDataSource() {
            self.sequence(env, self.getContig()?)
        } else {
            Ok(JObject::null())
        }
    }

    pub fn iterator(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<ByteArrayIterator<'j>> {
        match (&mut self.dataSource, &self.window) {
            (Some(src), Some(w)) => src.query(env, w),
            _ => ByteArrayIterator::new(env, env.new_byte_array(0)?),
        }
    }
    pub fn getBases(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JByteArray<'j>> {
        let (Some(src), Some(w)) = (&mut self.dataSource, &self.window) else {
            return Ok(env.new_byte_array(0)?);
        };
        let cache = match &self.cachedSequence {
            Some(cache) => cache,
            None => {
                let bases = prefetchBases(env, &mut **src, w)?;
                self.cachedSequence.insert(env.auto_local(bases))
            }
        };
        Ok(env.new_local_ref(&**cache)?.into())
    }
    pub fn getBasesInWindow(
        &mut self,
        env: &mut JNIEnv<'j>,
        window: Option<&SimpleInterval>,
    ) -> HtsResult<JByteArray<'j>> {
        let Some(w) = window.filter(|_| self.hasBackingDataSource()) else {
            return Ok(env.new_byte_array(0)?);
        };
        let trimmed = self.trimmed(env, w, 0, 0)?;
        prefetchBases(
            env,
            &mut **self.dataSource.as_mut().expect("checked source"),
            &trimmed,
        )
    }
    pub fn getBasesWithPadding(
        &mut self,
        env: &mut JNIEnv<'j>,
        leading: i32,
        trailing: i32,
    ) -> HtsResult<JByteArray<'j>> {
        let Some(w) = self.window.as_ref().filter(|_| self.hasBackingDataSource()) else {
            return Ok(env.new_byte_array(0)?);
        };
        let trimmed = self.trimmed(env, w, leading, trailing)?;
        prefetchBases(
            env,
            &mut **self.dataSource.as_mut().expect("checked source"),
            &trimmed,
        )
    }
    pub fn getForwardBases(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JByteArray<'j>> {
        let bases = self.getBases(env)?;
        let mid = self.getStart()?
            - self
                .window
                .as_ref()
                .ok_or_else(|| missing("window"))?
                .getStart();
        // The original uses the JVM default charset in both directions.
        let s = env.new_object("java/lang/String", "([B)V", &[(&bases).into()])?;
        let tail = env
            .call_method(s, "substring", "(I)Ljava/lang/String;", &[mid.into()])?
            .l()?;
        Ok(env.call_method(tail, "getBytes", "()[B", &[])?.l()?.into())
    }

    pub fn setWindow(&mut self, env: &mut JNIEnv, leading: i32, trailing: i32) -> HtsResult<()> {
        if leading < 0 {
            return Err(window_error("Reference window starts after the current interval", 304));
        }
        if trailing < 0 {
            return Err(window_error("Reference window ends before the current interval", 307));
        }
        self.window = match self.interval.as_ref() {
            Some(loc) if leading != 0 || trailing != 0 => {
                Some(self.trimmed(env, loc, leading, trailing)?)
            }
            other => other.cloned(),
        };
        self.cachedSequence = None;
        Ok(())
    }
    pub fn numWindowLeadingBases(&self) -> i32 {
        match (&self.interval, &self.window) {
            (Some(i), Some(w)) => i.getStart() - w.getStart(),
            _ => 0,
        }
    }
    pub fn numWindowTrailingBases(&self) -> i32 {
        match (&self.interval, &self.window) {
            (Some(i), Some(w)) => w.getEnd() - i.getEnd(),
            _ => 0,
        }
    }
    fn trimmed(
        &self,
        env: &mut JNIEnv,
        w: &SimpleInterval,
        leading: i32,
        trailing: i32,
    ) -> HtsResult<SimpleInterval> {
        SimpleInterval::new(
            Some(w.getContig()),
            calculateWindowStart(w, leading),
            self.calculateWindowStop(env, w, trailing)?,
        )
        .map_err(interval_error)
    }
    fn calculateWindowStop(
        &self,
        env: &mut JNIEnv,
        locus: &SimpleInterval,
        trailing: i32,
    ) -> HtsResult<i32> {
        self.trimToContigLength(
            env,
            locus.getContig(),
            locus.getEnd().wrapping_add(trailing),
        )
    }
    fn trimToContigLength(&self, env: &mut JNIEnv, contig: &str, end: i32) -> HtsResult<i32> {
        Ok(end.min(self.getContigLength(env, contig)?))
    }
    fn getContigLength(&self, env: &mut JNIEnv, contig: &str) -> HtsResult<i32> {
        if let Some(slot) = self.traversalLength {
            if let Some((name, length)) = slot.borrow().as_ref() {
                if name == contig {
                    return Ok(*length);
                }
            }
        }
        let sequence = self.sequence(env, contig)?;
        if sequence.is_null() {
            return Err(Failure(
                2,
                format!(
                    "Given reference file does not have data at the requested contig({contig})!"
                ),
            ));
        }
        let sequence = env.auto_local(sequence);
        let length = env
            .call_method(&sequence, "getSequenceLength", "()I", &[])?
            .i()?;
        if let Some(slot) = self.traversalLength {
            slot.replace(Some((contig.to_owned(), length)));
        }
        Ok(length)
    }
    pub fn getBase(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<i8> {
        let bases = self.getBases(env)?;
        let bases = env.auto_local(bases);
        let idx = self.getStart()?
            - self
                .window
                .as_ref()
                .ok_or_else(|| missing("window"))?
                .getStart();
        let mut base = [0];
        if let Err(error) = env.get_byte_array_region(&bases, idx, &mut base) {
            // Bytecode uses a single array load. JNI's range-check exception
            // describes a region instead of the failed Java array index.
            if crate::reference_types::exception_if(env, "java/lang/ArrayIndexOutOfBoundsException")?.is_some() {
                let length = env.get_array_length(&*bases)?;
                let message = format!("java.lang.ArrayIndexOutOfBoundsException: Index {idx} out of bounds for length {length}");
                return Err(crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.engine.ReferenceContext",
                    "getBase",
                    "ReferenceContext.java",
                    411,
                ).native(Failure(3, message)));
            }
            return Err(error.into());
        }
        Ok(base[0])
    }
    pub fn getKmerAround(
        &mut self,
        env: &mut JNIEnv<'j>,
        center: i32,
        numBasesOnEachSide: i32,
    ) -> HtsResult<Option<JString<'j>>> {
        if center < 1 {
            return Err(invalid("start position must be positive"));
        }
        let w = self.window.as_ref().ok_or_else(|| missing("window"))?;
        if center < w.getStart() || center > w.getEnd() {
            return Err(invalid("position must be smaller than end position"));
        }
        let point =
            SimpleInterval::new(Some(w.getContig()), center, center).map_err(interval_error)?;
        let expanded = point
            .expandWithinContig(
                numBasesOnEachSide,
                self.getContigLength(env, w.getContig())?,
            )
            .map_err(interval_error)?
            .ok_or_else(|| missing("newWindow"))?;
        if expanded.getEnd() - expanded.getStart() < numBasesOnEachSide.wrapping_mul(2) {
            return Ok(None);
        }
        let bases = self.getBasesInWindow(env, Some(&expanded))?;
        Ok(Some(
            env.new_object("java/lang/String", "([B)V", &[(&bases).into()])?
                .into(),
        ))
    }
}
