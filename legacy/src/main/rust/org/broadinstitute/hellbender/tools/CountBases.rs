//! Rust translation of tools/CountBases.java, GATK 4.7.0.0.

pub(crate) fn apply(
    read: &mut crate::sam_record_read::ReadData,
) -> crate::reference_types::HtsResult<i64> {
    Ok(read.getLength()? as i64)
}

pub(crate) const SUMMARY: &str = "Count and print to standard output (and optionally to a file) the total number of bases in a SAM/BAM/CRAM file";

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(
    env: &mut jni::JNIEnv,
    output: Option<&str>,
    count: i64,
) -> crate::reference_types::HtsResult<()> {
    crate::optional_text_output::print(env, output, &count.to_string())
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_runtime::with_header_jvm(|env| {
        crate::gatk_tool::cli::execute_in_jvm(
            crate::gatk_tool::cli::ReadTool::CountBases,
            args.to_vec(),
            env,
        )
    })
    .map_err(|e| e.1)
}
