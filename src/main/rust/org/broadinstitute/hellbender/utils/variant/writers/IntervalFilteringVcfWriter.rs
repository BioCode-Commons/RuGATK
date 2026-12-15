//! GATK 4.7.0.0 IntervalFilteringVcfWriter and its matching modes.
#![allow(non_snake_case)]
use crate::{
    genome_loc::GenomeLoc,
    java_stack_trace::{AtJavaSite, Site},
    logging_utils,
    reference_types::{Failure, HtsResult},
    sharding_vcf_writer::VariantContextWriter,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::sync::atomic::{AtomicI32, Ordering};

#[derive(Default, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    StartsIn,
    EndsIn,
    Overlaps,
    Contained,
    #[default]
    Anywhere,
}

const OWNER: &str =
    "org.broadinstitute.hellbender.utils.variant.writers.IntervalFilteringVcfWriter";
static FILTERED_COUNT: AtomicI32 = AtomicI32::new(0);

impl Mode {
    pub(crate) fn from_argument(value: &str) -> HtsResult<Self> {
        match value {
            "STARTS_IN"=>Ok(Self::StartsIn),"ENDS_IN"=>Ok(Self::EndsIn),"OVERLAPS"=>Ok(Self::Overlaps),"CONTAINED"=>Ok(Self::Contained),"ANYWHERE"=>Ok(Self::Anywhere),
            _=>Err(Failure(1,format!("Argument variant-output-filtering has a bad value: {value}. '{value}' is not a valid value for Mode. Allowed values are STARTS_IN (starts within any of the given intervals)\nENDS_IN (ends within any of the given intervals)\nOVERLAPS (overlaps any of the given intervals)\nCONTAINED (contained completely within a contiguous block of intervals without overlap)\nANYWHERE (no filtering)")))
        }
    }
    fn getName(self) -> &'static str {
        match self {
            Self::StartsIn => "STARTS_IN",
            Self::EndsIn => "ENDS_IN",
            Self::Overlaps => "OVERLAPS",
            Self::Contained => "CONTAINED",
            Self::Anywhere => "ANYWHERE",
        }
    }

    fn test(self, env: &mut JNIEnv, detector: &JObject, query: &JObject) -> HtsResult<bool> {
        let overlapsAny = |env: &mut JNIEnv, feature: &JObject| -> HtsResult<bool> {
            Ok(env
                .call_method(
                    detector,
                    "overlapsAny",
                    "(Lhtsjdk/samtools/util/Locatable;)Z",
                    &[feature.into()],
                )?
                .z()?)
        };
        match self {
            Self::StartsIn | Self::EndsIn => {
                let contig = env
                    .call_method(query, "getContig", "()Ljava/lang/String;", &[])?
                    .l()?;
                let getter = if self == Self::StartsIn {
                    "getStart"
                } else {
                    "getEnd"
                };
                let pos = env.call_method(query, getter, "()I", &[])?.i()?;
                let point = env.new_object(
                    "htsjdk/samtools/util/Interval",
                    "(Ljava/lang/String;II)V",
                    &[(&contig).into(), pos.into(), pos.into()],
                )?;
                overlapsAny(env, &point)
            }
            Self::Overlaps => overlapsAny(env, query),
            Self::Contained => {
                let overlaps = env
                    .call_method(
                        detector,
                        "getOverlaps",
                        "(Lhtsjdk/samtools/util/Locatable;)Ljava/util/Set;",
                        &[query.into()],
                    )?
                    .l()?;
                let iter = env
                    .call_method(overlaps, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
                    let interval = env
                        .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    let contained = env
                        .call_method(
                            &interval,
                            "contains",
                            "(Lhtsjdk/samtools/util/Locatable;)Z",
                            &[query.into()],
                        )?
                        .z()?;
                    env.delete_local_ref(interval)?;
                    if contained {
                        return Ok(true);
                    }
                }
                Ok(false)
            }
            Self::Anywhere => Ok(true),
        }
    }
}

pub(crate) struct IntervalFilteringVcfWriter {
    underlyingWriter: Box<dyn VariantContextWriter>,
    detector: GlobalRef,
    mode: Mode,
}
impl IntervalFilteringVcfWriter {
    pub(crate) fn new(
        env: &mut JNIEnv,
        writer: Box<dyn VariantContextWriter>,
        dictionary: &JObject,
        intervals: &[GenomeLoc],
        mode: Mode,
    ) -> HtsResult<Self> {
        if intervals.is_empty() {
            return Err(Failure(3,"java.lang.IllegalArgumentException: The collection is empty: collection must not be null or empty.".into()));
        }
        let list = env.new_object("java/util/ArrayList", "()V", &[])?;
        for interval in intervals {
            env.with_local_frame(6, |env| -> HtsResult<()> {
                let sequence = env
                    .call_method(
                        dictionary,
                        "getSequence",
                        "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                        &[interval.index.into()],
                    )?
                    .l()?;
                let contig = env
                    .call_method(sequence, "getSequenceName", "()Ljava/lang/String;", &[])?
                    .l()?;
                let loc = env.new_object(
                    "htsjdk/samtools/util/Interval",
                    "(Ljava/lang/String;II)V",
                    &[
                        (&contig).into(),
                        interval.start.into(),
                        interval.stop.into(),
                    ],
                )?;
                env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&loc).into()])?;
                Ok(())
            })?;
        }
        let detector = env
            .call_static_method(
                "htsjdk/samtools/util/OverlapDetector",
                "create",
                "(Ljava/util/List;)Lhtsjdk/samtools/util/OverlapDetector;",
                &[(&list).into()],
            )?
            .l()?;
        Ok(Self {
            underlyingWriter: writer,
            detector: env.new_global_ref(detector)?,
            mode,
        })
    }
}
impl VariantContextWriter for IntervalFilteringVcfWriter {
    fn writeHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.underlyingWriter.writeHeader(env, header)
    }
    fn setHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.underlyingWriter.setHeader(env, header)
    }
    fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let n = FILTERED_COUNT.load(Ordering::Relaxed);
        if n > 0 {
            logging_utils::log(env,OWNER,"info",&format!("Removed {n} variants from the output according to '{}' variant interval filtering rule.",self.mode.getName()))?;
        }
        self.underlyingWriter.close(env)
            .at_pending(env, Site::new(OWNER, "close", "IntervalFilteringVcfWriter.java", 154))
    }
    fn checkError(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.underlyingWriter.checkError(env)
    }
    fn add(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<()> {
        if self.mode.test(env, self.detector.as_obj(), vc)? {
            self.underlyingWriter.add(env, vc)
                .at_pending(env, Site::new(OWNER, "add", "IntervalFilteringVcfWriter.java", 169))
        } else {
            FILTERED_COUNT.fetch_add(1, Ordering::Relaxed);
            Ok(())
        }
    }
}
