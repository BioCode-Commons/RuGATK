//! HmerIndelLength uses the shared reference window for all selected fields.
use super::{exception, isSpecial, Hmer, HtsResult, Window, MOTIF_SIZE, VC};
use crate::flow_based_key_codec::baseArrayToKey;

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::FLOW_HMER_INDEL_LENGTH]
}

impl Window<'_> {
    fn getReferenceHmerPlus(&self, start: i32) -> Option<&[u8]> {
        let seq = self.bases.get(usize::try_from(start - self.start).ok()?..)?;
        let first = seq.first()?;
        let n = seq.iter().take_while(|b| *b == first).count();
        Some(&seq[..seq.len().min(n + MOTIF_SIZE)])
    }

    pub(super) fn isHmerIndel(&self, vc: &VC, order: &str) -> HtsResult<Option<Vec<Hmer>>> {
        let mut rows = Vec::with_capacity(vc.getAlternateAlleles().len());
        // The reference haplotype and its key are the same for every alternate.
        let mut shared = None;
        for alt in vc.getAlternateAlleles() {
            let mut entry = Hmer::default();
            if !isSpecial(alt) {
                if shared.is_none() {
                    let index = vc.getStart() - 1 - self.start;
                    let before = self.bases.get(index as usize).ok_or_else(|| {
                        let msg = if index < 0 {
                            format!("the index cannot be negative: {index}")
                        } else {
                            format!("the index points past the last element of the collection or array: {index} > {}", self.bases.len() as i64 - 1)
                        };
                        exception("java.lang.IllegalArgumentException", &msg)
                    })?;
                    let Some(after) = self.getReferenceHmerPlus(vc.getEnd().saturating_add(1)) else {
                        return Ok(None);
                    };
                    let prefix = std::slice::from_ref(before);
                    let hap = [prefix, vc.getReference().getBases(), after].concat();
                    let key = baseArrayToKey(&hap, order)?;
                    shared = Some((prefix, after, hap, key));
                }
                if let Some((before, after, hap, key)) = &shared {
                    let altKey = baseArrayToKey(&[*before, alt.getBases(), *after].concat(), order)?;
                    if key.len() == altKey.len() {
                        let mut diffs = key.iter().zip(&altKey).enumerate().filter(|(_, (a, b))| a != b);
                        if let Some((i, (&a, &b))) = diffs.next() {
                            if diffs.next().is_none() && a.max(b) != 0 {
                                entry.length = a.max(b);
                                let nuc = order.as_bytes()[i % order.encode_utf16().count()];
                                entry.nucleotide = char::from_u32(nuc as i8 as u16 as u32);
                                if alt.length() != vc.getReference().length() {
                                    let from = key[..=i].iter().sum::<i32>() as usize;
                                    entry.right = Some(String::from_utf8_lossy(
                                        &hap[from..hap.len().min(from + MOTIF_SIZE)]
                                    ).into_owned());
                                }
                            }
                        }
                    }
                }
            }
            rows.push(entry);
        }
        Ok(Some(rows))
    }
}
