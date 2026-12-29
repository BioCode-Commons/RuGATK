//! HmerMotifs key order and values from the shared reference window.
use super::{exception, Hmer, HtsResult, Window, MOTIF_SIZE, VC};

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::FLOW_LEFT_MOTIF, crate::gatk_vcf_constants::FLOW_RIGHT_MOTIF]
}

impl Window<'_> {
    pub(super) fn getLeftMotif(&self, vc: &VC) -> Option<Vec<String>> {
        let m = self.getRefMotif(vc.getStart() - MOTIF_SIZE as i32, MOTIF_SIZE)?;
        let reference = vc.getReference();
        Some(vc.getAlternateAlleles().iter().map(|a| {
            if reference.length() == a.length() {
                String::from_utf8_lossy(m).into_owned()
            } else {
                let mut motif = String::from_utf8_lossy(&m[1..]).into_owned();
                motif.push(char::from(reference.getBases()[0]));
                motif
            }
        }).collect())
    }

    pub(super) fn getRightMotif(&self, vc: &VC, rows: Option<&[Hmer]>) -> HtsResult<Option<Vec<String>>> {
        let start = vc.getStart().wrapping_add(vc.getReference().length());
        let Some(m) = self.getRefMotif(start, MOTIF_SIZE) else { return Ok(None) };
        let rows = rows.ok_or_else(|| exception("java.lang.NullPointerException",
            "Cannot invoke \"java.util.List.size()\" because \"localContext.rightMotif\" is null"))?;
        Ok(Some(rows.iter().map(|r| r.right.clone().unwrap_or_else(||
            String::from_utf8_lossy(m).into_owned())).collect()))
    }
}
