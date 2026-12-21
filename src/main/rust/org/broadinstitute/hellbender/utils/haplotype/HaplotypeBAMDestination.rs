//! Common header and read group for haplotype BAM destinations.
#![allow(non_snake_case)]
use crate::{
    java_stack_trace::{AtJavaSite, Site},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

const SAMPLE_TAG: &str = "HC";

fn constructor(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.haplotype.HaplotypeBAMDestination",
        "<init>",
        "HaplotypeBAMDestination.java",
        line,
    )
}

pub struct HaplotypeBAMDestination {
    bamOutputHeader: GlobalRef,
    haplotypeReadGroupID: Option<String>,
}

impl HaplotypeBAMDestination {
    /// None corresponds to Optional.empty(), not a null Optional.
    pub fn new(
        env: &mut JNIEnv,
        sourceHeader: &JObject,
        haplotypeReadGroupID: Option<&str>,
    ) -> HtsResult<Self> {
        if sourceHeader.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: sourceHeader cannot be null".into(),
            )
            .at_runtime(&[
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                ),
                constructor(31),
            ]));
        }
        env.with_local_frame(32, |env| {
            let header = env
                .new_object("htsjdk/samtools/SAMFileHeader", "()V", &[])
                .at_pending(env, constructor(35))?;
            let dictionary = env
                .call_method(
                    sourceHeader,
                    "getSequenceDictionary",
                    "()Lhtsjdk/samtools/SAMSequenceDictionary;",
                    &[],
                )
                .at_pending(env, constructor(36))?
                .l()?;
            env.call_method(
                &header,
                "setSequenceDictionary",
                "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                &[(&dictionary).into()],
            )
            .at_pending(env, constructor(36))?;
            let coordinate = env
                .get_static_field(
                    "htsjdk/samtools/SAMFileHeader$SortOrder",
                    "coordinate",
                    "Lhtsjdk/samtools/SAMFileHeader$SortOrder;",
                )
                .at_pending(env, constructor(37))?
                .l()?;
            env.call_method(
                &header,
                "setSortOrder",
                "(Lhtsjdk/samtools/SAMFileHeader$SortOrder;)V",
                &[(&coordinate).into()],
            )
            .at_pending(env, constructor(37))?;

            let groups = env
                .new_object("java/util/ArrayList", "()V", &[])
                .at_pending(env, constructor(39))?;
            let original = env
                .call_method(sourceHeader, "getReadGroups", "()Ljava/util/List;", &[])
                .at_pending(env, constructor(40))?
                .l()?;
            env.call_method(
                &groups,
                "addAll",
                "(Ljava/util/Collection;)Z",
                &[(&original).into()],
            )
            .at_pending(env, constructor(40))?;
            if let Some(id) = haplotypeReadGroupID {
                let id = env.new_string(id)?;
                let rg = env
                    .new_object(
                        "htsjdk/samtools/SAMReadGroupRecord",
                        "(Ljava/lang/String;)V",
                        &[(&id).into()],
                    )
                    .at_pending(env, constructor(44))?;
                let sample = env.new_string(SAMPLE_TAG)?;
                env.call_method(
                    &rg,
                    "setSample",
                    "(Ljava/lang/String;)V",
                    &[(&sample).into()],
                )
                .at_pending(env, constructor(45))?;
                let center = env.new_string("BI")?;
                env.call_method(
                    &rg,
                    "setSequencingCenter",
                    "(Ljava/lang/String;)V",
                    &[(&center).into()],
                )
                .at_pending(env, constructor(46))?;
                env.call_method(&groups, "add", "(Ljava/lang/Object;)Z", &[(&rg).into()])
                    .at_pending(env, constructor(47))?;
            }
            env.call_method(
                &header,
                "setReadGroups",
                "(Ljava/util/List;)V",
                &[(&groups).into()],
            )
            .at_pending(env, constructor(50))?;

            let original = env
                .call_method(sourceHeader, "getProgramRecords", "()Ljava/util/List;", &[])
                .at_pending(env, constructor(51))?
                .l()?;
            let programs = env
                .new_object(
                    "java/util/ArrayList",
                    "(Ljava/util/Collection;)V",
                    &[(&original).into()],
                )
                .at_pending(env, constructor(51))?;
            let id = env.new_string("HaplotypeBAMWriter")?;
            let program = env
                .new_object(
                    "htsjdk/samtools/SAMProgramRecord",
                    "(Ljava/lang/String;)V",
                    &[(&id).into()],
                )
                .at_pending(env, constructor(52))?;
            env.call_method(
                &programs,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&program).into()],
            )
            .at_pending(env, constructor(52))?;
            env.call_method(
                &header,
                "setProgramRecords",
                "(Ljava/util/List;)V",
                &[(&programs).into()],
            )
            .at_pending(env, constructor(53))?;
            Ok(Self {
                bamOutputHeader: env.new_global_ref(header)?,
                haplotypeReadGroupID: haplotypeReadGroupID.map(str::to_owned),
            })
        })
    }

    pub fn getHaplotypeReadGroupID(&self) -> Option<&str> {
        self.haplotypeReadGroupID.as_deref()
    }

    pub fn getHaplotypeSampleTag(&self) -> &'static str {
        SAMPLE_TAG
    }

    pub fn getBAMOutputHeader(&self) -> &JObject<'static> {
        self.bamOutputHeader.as_obj()
    }
}
