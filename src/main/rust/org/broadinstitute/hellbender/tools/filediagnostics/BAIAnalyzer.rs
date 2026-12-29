use super::{exception, GATKPath, HtsResult, IO};
use ruhtsjdk::htsjdk::samtools::BAMIndexer;

pub(super) fn doAnalysis(input: &GATKPath<'_>, output: Option<&GATKPath<'_>>) -> HtsResult<()> {
    // The status message uses the tagged display name. The actual output
    // is a java.io.File constructed from the untagged raw string.
    match output {
        Some(name) => println!("\nOutput written to {name}\n"),
        None => println!("\nOutput written to null\n"),
    }
    let path = input.toPath()?;
    let output = output.ok_or_else(|| exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()" because "this.outputPath" is null"#,
    ))?;
    let name = rupicard_jdk::java::io::file::file_name(output.getRawInputString());
    if !path.exists() {
        return Err(exception(IO, path.display()));
    }
    BAMIndexer::createAndWriteIndex(path, name, true)
        .map_err(|e| exception("htsjdk.samtools.SAMException", e))
}
