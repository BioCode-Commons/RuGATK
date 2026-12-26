use super::{exception, HtsPath, HtsResult, IOPath, RUNTIME};
use ruhtsjdk::htsjdk::samtools::CRAMCRAIIndexer;
use std::{fs::File, io::{BufReader, Write}};

pub(super) fn doAnalysis(input: &HtsPath, out: &mut impl Write) -> HtsResult<()> {
    let path = input.toPath().map_err(|e| exception(RUNTIME, e))?;
    let file = File::open(path).map_err(|_| exception(RUNTIME, format!(
        "Could not create open input stream for {} (as URI {})", input.getRawInputString(), input.getURIString()
    )))?;
    let index = CRAMCRAIIndexer::readIndex(BufReader::new(file)).map_err(|e| exception(RUNTIME, e))?;
    writeln!(out, "\nSeqId AlignmentStart AlignmentSpan ContainerOffset SliceOffset SliceSize\n")
        .map_err(|e| exception(RUNTIME, e))?;
    for entry in index.getCRAIEntries() {
        writeln!(out, "{}", entry.toString()).map_err(|e| exception(RUNTIME, e))?;
    }
    Ok(())
}
