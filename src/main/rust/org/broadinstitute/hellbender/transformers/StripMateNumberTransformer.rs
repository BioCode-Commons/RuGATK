//! Remove only a terminal FASTQ mate suffix. Whitespace-only edits are not performed.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception, read_transformer::ReadTransformer};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct StripMateNumberTransformer;
impl ReadTransformer for StripMateNumberTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let name = read.getReadName().ok_or_else(||exception("java.lang.NullPointerException",
            "Cannot invoke \"String.trim()\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getName()\" is null"))?;
        let name = name.trim_matches(|ch| ch <= ' ');
        if let Some(pair) = name.strip_suffix("/1").or_else(|| name.strip_suffix("/2")) {
            let value = pair.trim_matches(|ch| ch <= ' ').to_owned();
            read.setReadName(value.as_str());
        }
        Ok(())
    }
}
