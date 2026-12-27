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
        // VariantAnnotator requests a 100-base window around its input.
        Self::annotateInWindow(reference, vc, 1, i32::MAX, info)
    }
}

impl ReferenceBases {
    pub(super) fn annotateInWindow(
        reference: Option<&mut ReferenceContext>, vc: &VC,
        first: i32, last: i32, info: &mut Fields,
    ) -> HtsResult<()> {
        let mut sequence = [b'N'; REFERENCE_CONTEXT_LENGTH];
        if let Some(context) = reference {
            // The caller's window can end before a trimmed allele's 21st
            // base. GATK pads on the right without reading beyond the window.
            let start = (vc.getStart() - NUM_BASES_ON_EITHER_SIDE).max(first);
            let end = start.saturating_add(REFERENCE_CONTEXT_LENGTH as i32 - 1).min(last);
            let local = context.getBases(vc.getContig(), start, end)?;
            sequence[..local.len()].copy_from_slice(&local);
        }
        // Without a FASTA the walker supplies an empty, non-null context.
        let localBases = std::str::from_utf8(&sequence).map_err(internal)?;
        info.push((REFERENCE_BASES_KEY, localBases.into()));
        Ok(())
    }
}
