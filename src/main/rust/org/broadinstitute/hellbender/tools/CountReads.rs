//! Rust translation of tools/CountReads.java, GATK 4.7.0.0.

pub(crate) fn apply(
    _: &mut crate::sam_record_read::ReadData,
) -> crate::reference_types::HtsResult<i64> {
    Ok(1)
}

pub(crate) const SUMMARY: &str = "Count and print to standard output (and optionally to a file) the total number of reads in a SAM/BAM/CRAM file";

#[allow(non_snake_case)]
pub(crate) fn onTraversalSuccess(
    env: &mut jni::JNIEnv,
    output: Option<&str>,
    count: i64,
) -> crate::reference_types::HtsResult<()> {
    crate::command_line_program::toolInfo(
        env,
        "org.broadinstitute.hellbender.tools.CountReads",
        &format!("CountReads counted {count} total reads"),
    )?;
    crate::optional_text_output::print_on_traversal_success(
        env,
        output,
        &count.to_string(),
        crate::java_stack_trace::Site::new(
            "org.broadinstitute.hellbender.tools.CountReads",
            "onTraversalSuccess",
            "CountReads.java",
            51,
        ),
    )
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_runtime::with_header_jvm(|env| {
        crate::gatk_tool::cli::execute_in_jvm(
            crate::gatk_tool::cli::ReadTool::CountReads,
            args.to_vec(),
            env,
        )
    })
    .map_err(|e| e.1)
}
