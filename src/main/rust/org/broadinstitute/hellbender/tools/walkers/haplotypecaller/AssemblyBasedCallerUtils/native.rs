//! Translate assembled events into a merged site's supporting haplotypes.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_event_map_native::EventMap,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use std::collections::HashSet;

/// Borrow the region's event maps. A partially determined haplotype can
/// provide evidence at its determined position only.
pub trait ActiveHaplotype {
    fn getEventMap(&self) -> &EventMap;
    fn getDeterminedPosition(&self) -> Option<i64> {
        None
    }
}

pub fn getVariantsFromActiveHaplotypes<H: ActiveHaplotype>(
    loc: i32,
    haplotypes: &[H],
    includeSpanningEvents: bool,
) -> HtsResult<Vec<VariantContext>> {
    let mut events = HashSet::new();
    let mut result = Vec::new();
    for (hapNumber, haplotype) in haplotypes.iter().enumerate() {
        for event in haplotype.getEventMap().getOverlappingEvents(loc) {
            if (includeSpanningEvents || event.getStart() == loc) && events.insert(event) {
                result.push(event.convertToVariantContext(format!("HC{hapNumber}"))?);
            }
        }
    }
    Ok(result)
}

/// Ordered keys match the LinkedHashMap, including unsupported alternates.
/// Entries borrow the original haplotype objects and preserve row identity.
pub fn createAlleleMapper<'a, H: ActiveHaplotype>(
    mergedVC: &VariantContext,
    loc: i32,
    haplotypes: &'a [H],
    emitSpanningDels: bool,
) -> HtsResult<Vec<(Allele, Vec<&'a H>)>> {
    let reference = mergedVC.getReference();
    let mut result = Vec::with_capacity(mergedVC.getAlleles().len());
    result.push((reference.clone(), Vec::new()));
    result.extend(
        mergedVC
            .getAlternateAlleles()
            .iter()
            .filter(|a| !a.isSymbolic())
            .map(|a| (a.clone(), Vec::new())),
    );
    for h in haplotypes {
        if h.getDeterminedPosition()
            .is_some_and(|p| p != i64::from(loc))
        {
            continue;
        }
        let overlaps = h.getEventMap().getOverlappingEvents(loc);
        if overlaps.is_empty() {
            result[0].1.push(h);
            continue;
        }
        for event in overlaps {
            if event.getStart() != loc {
                if emitSpanningDels {
                    let index = match result.iter().position(|(a, _)| a == &Allele::SPAN_DEL) {
                        Some(i) => i,
                        None => {
                            result.push((Allele::SPAN_DEL, Vec::new()));
                            result.len() - 1
                        }
                    };
                    result[index].1.push(h);
                } else {
                    result[0].1.push(h);
                }
                // The first spanning event ends this haplotype's scan.
                break;
            }
            let refLength = event.refAllele().length();
            if refLength > reference.length() {
                continue;
            }
            let Some(target) = crate::gatk_variant_context_utils_native::createAlleleMapping(
                reference,
                event.refAllele(),
                event.altAllele(),
            )?
            else {
                continue;
            };
            if let Some((_, support)) = result.iter_mut().find(|(a, _)| a == target.as_ref()) {
                support.push(h);
            }
        }
    }
    Ok(result)
}

pub const EXT_COLLAPSED_TAG: &str = "XC";

/// Called only for the source-ordered active events after span replacement.
pub(crate) fn makeMergedVariantContext(
    vcs: &[VariantContext],
) -> HtsResult<Option<VariantContext>> {
    crate::gatk_variant_context_utils_native::simpleMerge(vcs)
}
