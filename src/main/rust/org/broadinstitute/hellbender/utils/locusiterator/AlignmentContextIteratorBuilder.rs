//! Build a covered-only or all-loci LIBS stream in SAM header sample order.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, java_stack_trace::Site, reference_types::HtsResult};
pub(super) fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.locusiterator.AlignmentContextIteratorBuilder",
        method,
        "AlignmentContextIteratorBuilder.java",
        line,
    )
}
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

/// Collectors.toSet() in the pinned JDK uses a HashSet, including for
/// read groups with null SM. A sorted list would change pileup order.
pub(crate) fn samplesFromHeader(
    env: &mut JNIEnv,
    header: &JObject,
) -> HtsResult<Vec<Option<String>>> {
    env.with_local_frame(12, |env| {
        let set = env.new_object("java/util/HashSet", "()V", &[])?;
        let groups = invoke!(env, header, "getReadGroups", "()Ljava/util/List;", &[])?.l()?;
        let it = invoke!(env, &groups, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let group = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let group = env.auto_local(group);
            let sample = invoke!(env, &*group, "getSample", "()Ljava/lang/String;", &[])?.l()?;
            let sample = env.auto_local(sample);
            invoke!(
                env,
                &set,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*sample).into()]
            )?;
        }
        let it = invoke!(env, &set, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut result = Vec::new();
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let name = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let name = env.auto_local(JString::from(name));
            result.push(if name.is_null() {
                None
            } else {
                Some(env.get_string(&name)?.into())
            });
        }
        Ok(result)
    })
}

use crate::{
    interval_alignment_context_iterator::IntervalAlignmentContextIterator,
    libs_downsampling_info::LIBSDownsamplingInfo, locus_iterator_by_state::LocusIteratorByState,
    reference_types::Failure, simple_interval::SimpleInterval,
};

pub struct AlignmentContextIteratorBuilder {
    isEmitEmptyLoci: bool,
    isIncludeDeletions: bool,
    isIncludeNs: bool,
    downsamplingInfo: LIBSDownsamplingInfo,
}
impl Default for AlignmentContextIteratorBuilder {
    fn default() -> Self {
        Self {
            isEmitEmptyLoci: false,
            isIncludeDeletions: true,
            isIncludeNs: false,
            downsamplingInfo: LocusIteratorByState::NO_DOWNSAMPLING,
        }
    }
}
impl AlignmentContextIteratorBuilder {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn setEmitEmptyLoci(&mut self, value: bool) {
        self.isEmitEmptyLoci = value;
    }
    pub fn setIncludeDeletions(&mut self, value: bool) {
        self.isIncludeDeletions = value;
    }
    pub fn setIncludeNs(&mut self, value: bool) {
        self.isIncludeNs = value;
    }
    pub fn setDownsamplingInfo(&mut self, info: LIBSDownsamplingInfo) {
        self.downsamplingInfo = info;
    }
    /// The returned iterator accepts filtered records through pushSAMRecord.
    /// None means no interval selection; an explicitly empty list is distinct.
    pub fn build(
        &self,
        env: &mut JNIEnv,
        header: &JObject,
        intervalsForTraversal: Option<Vec<SimpleInterval>>,
        dictionary: Option<&JObject>,
        isReference: bool,
    ) -> HtsResult<LocusIteratorByState> {
        if header.is_null() {
            let err = Failure(
                3,
                "java.lang.IllegalArgumentException: Header cannot be null".into(),
            );
            let frame = Site::new(
                "org.broadinstitute.hellbender.utils.Utils",
                "nonNull",
                "Utils.java",
                643,
            );
            return Err(site("build", 68).native(frame.native(err)));
        }
        let dictionary = dictionary.filter(|d| !d.is_null());
        self.createAlignmentContextIterator(
            env,
            header,
            intervalsForTraversal,
            dictionary,
            dictionary.is_some() && isReference,
        )
    }
    fn createAlignmentContextIterator(
        &self,
        env: &mut JNIEnv,
        header: &JObject,
        intervals: Option<Vec<SimpleInterval>>,
        dictionary: Option<&JObject>,
        isReference: bool,
    ) -> HtsResult<LocusIteratorByState> {
        let mut libs =
            LocusIteratorByState::withDownsamplingInfo(env, header, self.downsamplingInfo, None)?;
        libs.setIncludeDeletions(self.isIncludeDeletions);
        libs.setIncludeNs(self.isIncludeNs);
        if self.isEmitEmptyLoci {
            let dict = Self::validateEmitEmptyLociParameters(
                env,
                dictionary,
                intervals.is_some(),
                isReference,
            )?;
            let intervals = match intervals {
                Some(v) => v,
                None => crate::interval_utils::getAllIntervalsForReference(env, dict)?,
            };
            libs.emptyLoci = Some(IntervalAlignmentContextIterator::new(
                env, header, intervals,
            )?);
        } else if let Some(intervals) = intervals {
            libs.intervals = Some(
                crate::interval_overlapping_iterator::IntervalOverlappingIterator::fromIntervals(
                    env, header, intervals,
                )?,
            );
        }
        Ok(libs)
    }
    fn validateEmitEmptyLociParameters<'a, 'j>(
        env: &mut JNIEnv,
        dictionary: Option<&'a JObject<'j>>,
        specified: bool,
        isReference: bool,
    ) -> HtsResult<&'a JObject<'j>> {
        let dict = dictionary.ok_or_else(|| {
            Failure(2,concat!(
             "No sequence dictionary nor reference specified.  Therefore, emitting empty loci is impossible ",
             "and this tool cannot be run.  The easiest fix here is to specify a reference dictionary."
            ).into()).with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
                &[site("validateEmitEmptyLociParameters",138),site("createAlignmentContextIterator",110),site("build",71)])
        })?;
        if !isReference && !specified {
            let warning=concat!("* Running this tool without a reference nor intervals can yield unexpected results, ",
            "since it will emit results for loci with no reads.  A sequence dictionary has been found and ",
            "the intervals will be derived from this.  The easiest way avoid this message is to specify a reference.");
            let border = "****************************************";
            for message in [border, warning, border] {
                crate::logging_utils::log(env,"org.broadinstitute.hellbender.utils.locusiterator.AlignmentContextIteratorBuilder","warn",message)?;
            }
        }
        Ok(dict)
    }
}
