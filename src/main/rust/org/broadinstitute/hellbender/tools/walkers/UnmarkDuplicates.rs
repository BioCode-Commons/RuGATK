//! UnmarkDuplicates clears the SAM duplicate flag on every read accepted by ReadWalker.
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
pub(crate) const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.UnmarkDuplicates";
pub(crate) const USAGE_DETAILS:&str="Simple tool to unmark duplicates in a SAM/BAM/CRAM file. Clears the 0x400 SAM flag bit on all reads.";
pub(crate) fn getDefaultReadFilters() -> &'static str {
    "AllowAllReadsReadFilter"
}
pub fn run_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::UnmarkDuplicates, args)
}
pub(crate) struct UnmarkDuplicates;
impl SAMWriterReadWalker for UnmarkDuplicates {
    const OWNER: &'static str = OWNER;
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &Options,
    ) -> HtsResult<SAMFileGATKReadWriter> {
        engine
            .createSAMWriter(env, opt, "GATK UnmarkDuplicates", true)
            .at_pending(
                env,
                Site::new(OWNER, "onTraversalStart", "UnmarkDuplicates.java", 79),
            )
    }
    fn apply(read: &mut ReadData, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        read.setIsDuplicate(false)?;
        output.addRead(read).at_pending(
            read.env,
            Site::new(OWNER, "apply", "UnmarkDuplicates.java", 90),
        )
    }
    fn closeTool(env: &mut JNIEnv, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        output.close_at(env, Site::new(OWNER, "closeTool", "UnmarkDuplicates.java", 96))
    }
}
