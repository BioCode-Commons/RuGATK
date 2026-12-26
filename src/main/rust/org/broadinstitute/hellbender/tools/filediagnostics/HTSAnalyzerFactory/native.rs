use super::{exception, hts_analyzer::HTSAnalyzer, HtsPath, HtsResult, IOPath, RUNTIME};
use ruhtsjdk::htsjdk::samtools::util::FileExtensions;

pub(super) fn getFileAnalyzer(input: &HtsPath, countLimit: i64) -> HtsResult<HTSAnalyzer> {
    let name = input.getRawInputString();
    println!("{name}");
    if input.isCram() {
        Ok(HTSAnalyzer::Cram(countLimit))
    } else if input.hasExtension(FileExtensions::CRAM_INDEX).map_err(|e| exception(RUNTIME, e))? {
        Ok(HTSAnalyzer::Crai)
    } else if input.hasExtension(FileExtensions::BAI_INDEX).map_err(|e| exception(RUNTIME, e))? {
        Ok(HTSAnalyzer::Bai)
    } else {
        Err(exception(RUNTIME, format!("Unsupported diagnostic file type: {name}")))
    }
}
