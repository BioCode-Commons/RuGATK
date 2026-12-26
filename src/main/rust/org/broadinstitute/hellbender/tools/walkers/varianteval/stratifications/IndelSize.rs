use super::*;
pub(super) const MAX_INDEL_SIZE: i32 = 100;
pub(super) fn states() -> Vec<String> {
    (-MAX_INDEL_SIZE..=MAX_INDEL_SIZE)
        .map(|i| i.to_string())
        .collect()
}
pub(super) fn getRelevantStates(vc: &VC) -> Option<usize> {
    if !vc.isIndel() || !vc.isBiallelic() {
        return None;
    }
    // The original uses the allele length including the common anchor base.
    let size = if vc.isSimpleInsertion() {
        vc.getAlternateAlleles().first()?.length()
    } else if vc.isSimpleDeletion() {
        -vc.getReference().length()
    } else {
        0
    };
    Some((size.clamp(-MAX_INDEL_SIZE, MAX_INDEL_SIZE) + MAX_INDEL_SIZE) as usize)
}
