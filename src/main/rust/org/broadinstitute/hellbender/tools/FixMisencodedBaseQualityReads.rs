//! ReadWalker that repairs Illumina quality encoding before writing each accepted read.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::{cli::Options, GATKTool, SAMWriterReadWalker},
    java_stack_trace::{AtJavaSite, Site},
    misencoded_base_quality_read_transformer::MisencodedBaseQualityReadTransformer,
    reference_types::HtsResult,
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    sam_record_read::ReadData,
};
use jni::JNIEnv;

const OWNER: &str = "org.broadinstitute.hellbender.tools.FixMisencodedBaseQualityReads";
const FILE: &str = "FixMisencodedBaseQualityReads.java";
pub(crate) const SUMMARY: &str = "Fixes Illumina base quality scores in a SAM/BAM/CRAM file";

pub(crate) struct FixMisencodedBaseQualityReads;
impl SAMWriterReadWalker for FixMisencodedBaseQualityReads {
    const OWNER: &'static str = OWNER;

    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>, engine: &GATKTool<'j>, opt: &Options,
    ) -> HtsResult<SAMFileGATKReadWriter> {
        engine.createSAMWriter(env, opt, "GATK FixMisencodedBaseQualityReads", true)
            .at_pending(env, Site::new(OWNER, "onTraversalStart", FILE, 38))
    }

    fn apply(read: &mut ReadData, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        let caller = Site::new(OWNER, "apply", FILE, 44);
        MisencodedBaseQualityReadTransformer::apply(read, caller)?;
        output.addRead(read).at_pending(read.env, caller)
    }

    fn closeTool(env: &mut JNIEnv, output: &SAMFileGATKReadWriter) -> HtsResult<()> {
        output.close_at(env, Site::new(OWNER, "closeTool", FILE, 50))
    }
}
