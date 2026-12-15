//! RevertBaseQualityScores restores original OQ values through the release HTSJDK decoder.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::{
        cli::{Options, ReadTool},
        GATKTool, SAMWriterReadWalker,
    },
    java_stack_trace::{AtJavaSite, Site},
    reference_types::HtsResult,
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    sam_record_read::ReadData,
};
use jni::JNIEnv;
pub(crate) const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.RevertBaseQualityScores";
pub(crate) const USAGE_DETAILS: &str = "Simple tool to revert the quality scores in a SAM/BAM/CRAM file. Copies the scores from the OQ tag to the quality scores.";
pub(crate) fn getDefaultReadFilters() -> &'static str {
    "AllowAllReadsReadFilter"
}
pub fn run_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::RevertBaseQualityScores, args)
}
pub(crate) struct RevertBaseQualityScores;
impl SAMWriterReadWalker for RevertBaseQualityScores {
    const OWNER: &'static str = OWNER;
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &Options,
    ) -> HtsResult<SAMFileGATKReadWriter> {
        engine
            .createSAMWriter(env, opt, "GATK RevertBaseQualityScores", true)
            .at_pending(
                env,
                Site::new(
                    OWNER,
                    "onTraversalStart",
                    "RevertBaseQualityScores.java",
                    42,
                ),
            )
    }
    fn apply(read: &mut ReadData, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        let quals = crate::read_utils::getOriginalBaseQualities(read).at_pending(
            read.env,
            Site::new(OWNER, "apply", "RevertBaseQualityScores.java", 52),
        )?;
        if let Some(quals) = quals {
            read.setBaseQualities(&quals).at_pending(
                read.env,
                Site::new(OWNER, "apply", "RevertBaseQualityScores.java", 54),
            )?;
        } else {
            let name = read
                .env
                .call_method(&read.obj, "getReadName", "()Ljava/lang/String;", &[])?
                .l()?;
            let name = read
                .env
                .call_static_method(
                    "java/lang/String",
                    "valueOf",
                    "(Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&name).into()],
                )?
                .l()?;
            let name: String = read
                .env
                .get_string(&jni::objects::JString::from(name))?
                .into();
            let message = format!("RevertQualityScores can only be applied to SAM/BAM files with original quality scores, caused by read: {name}");
            return Err(crate::read_walker::user_exception_at_apply(
                read,
                message,
                Site::new(OWNER, "apply", "RevertBaseQualityScores.java", 57),
            )?);
        }
        output.addRead(read).at_pending(
            read.env,
            Site::new(OWNER, "apply", "RevertBaseQualityScores.java", 59),
        )
    }
    fn closeTool(env: &mut JNIEnv, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        output.close_at(env, Site::new(OWNER, "closeTool", "RevertBaseQualityScores.java", 65))
    }
}
