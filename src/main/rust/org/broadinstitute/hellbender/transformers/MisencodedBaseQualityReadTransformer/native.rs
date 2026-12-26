//! Convert the defensive copy supplied by SAMRecordToGATKReadAdapter.
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

const ILLUMINA_ENCODING_FIX_VALUE: u8 = 31;
const MIXED_ENCODING: &str = "Bad input: while fixing mis-encoded base qualities we encountered a read that was correctly encoded; we cannot handle such a mixture of reads so unfortunately the BAM must be fixed with some other tool";

pub(crate) struct MisencodedBaseQualityReadTransformer;

impl MisencodedBaseQualityReadTransformer {
    pub(crate) fn apply(&self, mut read: SAMRecord) -> HtsResult<SAMRecord> {
        let mut quals = read.getBaseQualities().unwrap_or_default().to_vec();
        for b in &mut quals {
            // Java compound assignment narrows to a signed byte before
            // testing for a negative score. Preserve the unmodified record
            // if any base fails, even at the end of a long read.
            *b = b.wrapping_sub(ILLUMINA_ENCODING_FIX_VALUE);
            if (*b as i8) < 0 {
                return Err(Failure(2, MIXED_ENCODING.into()));
            }
        }
        // The adapter supplies ArrayUtils.EMPTY_BYTE_ARRAY for a missing
        // quality array. All values were validated above.
        read.setBaseQualitiesArray(quals);
        Ok(read)
    }
}
