//! Coordinate-sorted HTSJDK destination for HaplotypeBAMWriter.
#![allow(non_snake_case)]
use crate::{
    haplotype_bam_destination::HaplotypeBAMDestination,
    java_stack_trace::{AtJavaSite, CallerScope, Site},
    read_utils::createCommonSAMWriter,
    reference_types::{Failure, HtsResult},
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
};
use jni::{
    objects::{GlobalRef, JClass, JObject},
    JNIEnv,
};

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.haplotype.SAMFileDestination",
        method,
        "SAMFileDestination.java",
        line,
    )
}

fn read_utils(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.read.ReadUtils",
        method,
        "ReadUtils.java",
        line,
    )
}

pub struct SAMFileDestination {
    destination: HaplotypeBAMDestination,
    samWriter: SAMFileGATKReadWriter,
    samRecordClass: GlobalRef,
}

impl std::ops::Deref for SAMFileDestination {
    type Target = HaplotypeBAMDestination;

    fn deref(&self) -> &Self::Target {
        &self.destination
    }
}

impl SAMFileDestination {
    pub fn new(
        env: &mut JNIEnv,
        outPath: &JObject,
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        sourceHeader: &JObject,
        haplotypeReadGroupID: Option<&str>,
    ) -> HtsResult<Self> {
        let destination = HaplotypeBAMDestination::new(env, sourceHeader, haplotypeReadGroupID)
            .at(env, site("<init>", 35))?;
        let overload = read_utils("createCommonSAMWriter", 957);
        let caller = site("<init>", 36);
        crate::utils::nonNull(outPath).map_err(|e| {
            let utils = "org.broadinstitute.hellbender.utils.Utils";
            e.at_runtime(&[
                Site::new(utils, "nonNull", "Utils.java", 643),
                Site::new(utils, "nonNull", "Utils.java", 631),
                read_utils("createCommonSAMWriter", 976),
                overload,
                caller,
            ])
        })?;
        env.with_local_frame(32, |env| {
            let class = env.find_class("htsjdk/samtools/SAMRecord")?;
            let samRecordClass = env.new_global_ref(class)?;
            let samWriter = createCommonSAMWriter(
                env,
                outPath,
                &JObject::null(),
                destination.getBAMOutputHeader(),
                false,
                createBamOutIndex,
                createBamOutMD5,
                &JObject::null(),
            )
            .at_pending(env, overload)
            .at_pending(env, caller)
            .map_err(|e| {
                // No reference is supplied to the Path overload. Preserve its
                // MissingReference exception when a CRAM destination is requested.
                if e.0 == 2 && e.1 == "A reference file is required for writing CRAM files" {
                    let mut frames = vec![
                        read_utils("createCommonSAMWriterFromFactory", 1054),
                        read_utils("createCommonSAMWriter", 990),
                        overload,
                        caller,
                    ];
                    frames.extend(CallerScope::frames());
                    e.with_java_trace(
                        "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
                        &frames,
                    )
                } else {
                    e
                }
            })?;
            Ok(Self {
                destination,
                samWriter,
                samRecordClass,
            })
        })
    }

    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        self.samWriter.close_at(env, site("close", 50))
    }

    pub fn add(&self, env: &mut JNIEnv, read: &JObject) -> HtsResult<()> {
        if read.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: read cannot be null".into(),
            )
            .at_runtime(&[
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                ),
                site("add", 59),
            ]));
        }
        let class: &JClass = self.samRecordClass.as_obj().into();
        if !env.is_instance_of(read, class)? {
            return Err(Failure(
                3,
                "java.lang.ClassCastException: expected htsjdk.samtools.SAMRecord".into(),
            ));
        }
        // SAFETY: checked against the SAMRecord class retained at writer creation.
        unsafe { self.samWriter.addSAMRecord(env, read) }.at_pending(env, site("add", 60))
    }
}
