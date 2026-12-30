//! Local PathSeq scoring with physical input partitions and native file output.
#![allow(non_snake_case)]
use crate::{failure::HtsResult,user_exception::UserException};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
#[path="PathSeqScoreSpark/input.rs"] mod input;
#[path="PathSeqScoreSpark/options.rs"] mod options;
#[path="PathSeqScoreSpark/reduction.rs"] mod reduction;
#[path="PathSeqScoreSpark/metrics.rs"] mod metrics;
#[path="PathSeqScoreSpark/driver.rs"] mod driver;
const TOOL:&str="PathSeqScoreSpark";

pub fn run_os(args:&[impl AsRef<std::ffi::OsStr>])->std::process::ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(args,&options::specs(),
        crate::main_program::ToolUsage::PathSeqScoreSpark,None,options::bind,driver::run)
}

/// Keep the paired header's metadata and append only missing sequences/read
/// groups from the unpaired header, without remapping colliding identifiers.
pub fn joinBamHeaders(paired: Option<SAMFileHeader>, unpaired: Option<SAMFileHeader>) -> HtsResult<SAMFileHeader> {
    let Some(mut header)=paired else {
        return unpaired.ok_or_else(||UserException::BadInput("No headers were loaded"));
    };
    if let Some(other)=unpaired {
        if !header.equals(&other) {
            for record in other.getSequenceDictionary().getSequences() {
                if record.getSequenceName().is_some_and(|name|header.getSequenceDictionary().getSequence(name).is_none()) {
                    header.addSequence(record.clone()).map_err(|e|crate::queryname_sam::exception("java.lang.IllegalArgumentException",e))?;
                }
            }
            for group in other.getReadGroups() {
                if header.getReadGroup(group.getReadGroupId()).is_none() {
                    header.addReadGroup(group.clone()).map_err(|e|crate::queryname_sam::exception("java.lang.IllegalArgumentException",e))?;
                }
            }
        }
    }
    Ok(header)
}
