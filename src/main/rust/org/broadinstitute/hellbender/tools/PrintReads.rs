//! PrintReads.java. Write each read accepted by ReadWalker and close the output writer.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::{
        cli::{Options, ReadTool},
        GATKTool,
    },
    reference_types::HtsResult as Result,
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    sam_record_read::ReadData,
};
use jni::JNIEnv;
use std::process::ExitCode;
pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::Reads, args)
}
pub fn run(args: &[String]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(ReadTool::Reads, args)
}
use crate::java_stack_trace::{AtJavaSite, Site};
const OWNER: &str = "org.broadinstitute.hellbender.tools.PrintReads";

pub(crate) struct PrintReads;
impl crate::gatk_tool::SAMWriterReadWalker for PrintReads {
    const OWNER: &'static str = OWNER;
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &Options,
    ) -> Result<SAMFileGATKReadWriter> {
        engine
            .createSAMWriter(env, opt, "GATK PrintReads", true)
            .at_pending(
                env,
                Site::new(OWNER, "onTraversalStart", "PrintReads.java", 100),
            )
    }
    fn apply(read: &mut ReadData, output: &SAMFileGATKReadWriter) -> Result<()> {
        output
            .addRead(read)
            .at_pending(read.env, Site::new(OWNER, "apply", "PrintReads.java", 105))
    }
    fn closeTool(env: &mut JNIEnv, output: &SAMFileGATKReadWriter) -> Result<()> {
        output.close_at(env, Site::new(OWNER, "closeTool", "PrintReads.java", 111))
    }
}
