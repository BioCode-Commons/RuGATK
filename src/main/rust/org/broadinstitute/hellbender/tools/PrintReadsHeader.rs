//! PrintReadsHeader.traverse writes only the merged header through the original HTSJDK codec.
use crate::{
    gatk_tool::GATKTool,
    reference_types::{hts_path, pending, Failure, HtsResult as Result},
};
use jni::JNIEnv;
use std::process::ExitCode;
pub(crate) fn traverse<'j>(
    env: &mut JNIEnv<'j>,
    engine: &GATKTool<'j>,
    output: &str,
) -> Result<()> {
    let header = engine.getHeaderForReads(env)?;
    let destination = hts_path(env, output)?;
    let stream = env
        .call_method(
            &destination,
            "getOutputStream",
            "()Ljava/io/OutputStream;",
            &[],
        )?
        .l()?;
    let writer = env.new_object(
        "java/io/OutputStreamWriter",
        "(Ljava/io/OutputStream;)V",
        &[(&stream).into()],
    )?;
    let codec = env.new_object("htsjdk/samtools/SAMTextHeaderCodec", "()V", &[])?;
    let encoded = env
        .call_method(
            &codec,
            "encode",
            "(Ljava/io/Writer;Lhtsjdk/samtools/SAMFileHeader;)V",
            &[(&writer).into(), (&header).into()],
        )
        .map_err(|e| pending(env, e.into()));
    let closed = env
        .call_method(&writer, "close", "()V", &[])
        .map_err(|e| pending(env, Failure(2, e.to_string())));
    encoded?;
    closed?;
    Ok(())
}

pub fn run(args: &[String]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(crate::gatk_tool::cli::ReadTool::Header, args)
}
pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
    crate::gatk_tool::cli::run_with_args(crate::gatk_tool::cli::ReadTool::Header, args)
}
