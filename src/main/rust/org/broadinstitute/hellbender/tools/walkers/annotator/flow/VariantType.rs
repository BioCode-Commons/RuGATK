//! VariantType classification for the selected annotation window.
use super::{isSpecial, Hmer, VC};

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::FLOW_VARIANT_TYPE]
}

pub(super) fn variantType(vc: &VC, rows: Option<&[Hmer]>) -> &'static str {
    let alts = vc.getAlternateAlleles();
    if alts.iter().all(|a| isSpecial(a) || a.length() == vc.getReference().length()) {
        "snp"
    } else if rows.is_some_and(|rows| alts.iter().zip(rows).all(|(a, r)| isSpecial(a) || r.length != 0)) {
        "h-indel"
    } else {
        "non-h-indel"
    }
}
