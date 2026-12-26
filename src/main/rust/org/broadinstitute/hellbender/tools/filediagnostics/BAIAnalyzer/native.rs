use super::{exception, HtsPath, HtsResult, IOPath, IO};
use ruhtsjdk::htsjdk::samtools::BAMIndexer;

pub(super) fn doAnalysis(input: &HtsPath, output: &HtsPath) -> HtsResult<()> {
    // This analyzer alone uses new File(outputPath.getRawInputString()).
    let name = output.getRawInputString();
    println!("\nOutput written to {name}\n");
    let path = input.toPath().map_err(|e| exception(IO, e))?;
    if !path.exists() {
        return Err(exception(IO, path.display()));
    }
    BAMIndexer::createAndWriteIndex(path, name, true)
        .map_err(|e| exception("htsjdk.samtools.SAMException", e))
}
