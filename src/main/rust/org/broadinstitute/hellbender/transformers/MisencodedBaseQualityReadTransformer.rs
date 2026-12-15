//! Convert the defensive copy of the record's qualities from Illumina 64 to Phred 33.
#![allow(non_snake_case)]

use crate::{
    java_stack_trace::Site,
    reference_types::HtsResult,
    sam_record_read::ReadData,
};

const OWNER: &str = "org.broadinstitute.hellbender.transformers.MisencodedBaseQualityReadTransformer";
const FILE: &str = "MisencodedBaseQualityReadTransformer.java";
const ILLUMINA_ENCODING_FIX_VALUE: u8 = 31;
const MIXED_ENCODING: &str = "Bad input: while fixing mis-encoded base qualities we encountered a read that was correctly encoded; we cannot handle such a mixture of reads so unfortunately the BAM must be fixed with some other tool";

pub(crate) struct MisencodedBaseQualityReadTransformer;
impl MisencodedBaseQualityReadTransformer {
    pub(crate) fn apply(read: &mut ReadData, caller: Site) -> HtsResult<()> {
        // The adapter copies the HTSJDK array into owned Rust memory. Changes
        // to this copy do not reach the record if a later base is invalid.
        let mut qualities = read.getBaseQualitiesNoCopy()?;
        for quality in &mut qualities {
            *quality = quality.wrapping_sub(ILLUMINA_ENCODING_FIX_VALUE);
            if (*quality as i8) < 0 {
                return Err(crate::read_walker::user_exception_with_sites_at_apply(
                    read, MIXED_ENCODING.to_owned(),
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    &[Site::new(OWNER, "apply", FILE, 22), Site::new(OWNER, "apply", FILE, 11), caller],
                )?);
            }
        }
        let array = read.env.byte_array_from_slice(&qualities)?;
        read.set_validated_base_qualities(&array)
    }
}
