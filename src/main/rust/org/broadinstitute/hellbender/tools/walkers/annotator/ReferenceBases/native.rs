//! REF_BASES for the 100-base padded window used by VariantAnnotator.
use super::{
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    internal, HtsResult, ReferenceContext, VC,
};
use crate::gatk_vcf_constants::REFERENCE_BASES_KEY;

const NUM_BASES_ON_EITHER_SIDE: i32 = 10;
const REFERENCE_CONTEXT_LENGTH: usize = 2 * NUM_BASES_ON_EITHER_SIDE as usize + 1;

pub(super) struct ReferenceBases;

impl VariantAnnotation for ReferenceBases {
    fn getKeyNames(&self) -> &'static [&'static str] { &[REFERENCE_BASES_KEY] }
}

impl InfoFieldAnnotation for ReferenceBases {
    fn annotate(&mut self, reference: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        let mut sequence = [b'N'; REFERENCE_CONTEXT_LENGTH];
        if let Some(context) = reference {
            // The expanded ReferenceContext always contains this subwindow.
            // At the left edge GATK shifts it right, padding only on the right.
            let start = (vc.getStart() - NUM_BASES_ON_EITHER_SIDE).max(1);
            let end = start.saturating_add(REFERENCE_CONTEXT_LENGTH as i32 - 1);
            let local = context.getBases(vc.getContig(), start, end)?;
            sequence[..local.len()].copy_from_slice(&local);
        }
        // Without a FASTA the walker supplies an empty, non-null context.
        let localBases = std::str::from_utf8(&sequence).map_err(internal)?;
        info.push((REFERENCE_BASES_KEY, localBases.into()));
        Ok(())
    }
}
