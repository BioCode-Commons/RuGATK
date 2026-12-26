//! Truth sensitivity cutoffs and tranche selection, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::HtsResult,
    tranche::{doubleCompare, Tranche},
    truth_sensitivity_tranche::TruthSensitivityTranche,
    variant_datum::VariantDatum,
    variant_walker::native::user,
};

fn countCallsAtTruth(data: &[VariantDatum], minLOD: f64) -> i32 {
    data.iter()
        .filter(|d| d.atTruthSite && d.lod >= minLOD)
        .count() as i32
}

/// The selected index is a position in a stable LOD ordering. Include all
/// variants tied at the threshold when counting, even those preceding it.
pub(crate) fn trancheOfVariants(data: &[VariantDatum], minI: usize, total: i32) -> Tranche {
    let cutoff = data[minI].lod;
    let mut t = Tranche {
        minVQSLod: cutoff,
        accessibleTruthSites: total,
        ..Default::default()
    };
    let (mut kt, mut kv, mut nt, mut nv) = (0, 0, 0, 0);
    for d in data {
        if d.lod >= cutoff {
            if d.atTruthSite {
                t.callsAtTruthSites += 1
            }
            if d.isKnown {
                t.numKnown += 1;
                if d.isSNP {
                    if d.isTransition {
                        kt += 1
                    } else {
                        kv += 1
                    }
                }
            } else {
                t.numNovel += 1;
                if d.isSNP {
                    if d.isTransition {
                        nt += 1
                    } else {
                        nv += 1
                    }
                }
            }
        }
    }
    t.knownTiTv = kt as f64 / kv.max(1) as f64;
    t.novelTiTv = nt as f64 / nv.max(1) as f64;
    t
}

pub(crate) fn findTranches(
    data: &mut [VariantDatum],
    thresholds: &[f64],
) -> HtsResult<Vec<TruthSensitivityTranche>> {
    let total = countCallsAtTruth(data, f64::NEG_INFINITY);
    data.sort_by(|a, b| doubleCompare(a.lod, b.lod));
    let mut running = vec![0.; data.len()];
    let mut count = 0;
    for (i, d) in data.iter().enumerate().rev() {
        if d.atTruthSite {
            count += 1
        }
        running[i] = 1.0 - count as f64 / total as f64;
    }
    let mut tranches = Vec::with_capacity(thresholds.len());
    for &ts in thresholds {
        let target = 1. - ts / 100.;
        if let Some(i) = running.iter().position(|&x| x >= target) {
            tranches.push(TruthSensitivityTranche::fromTranche(
                ts,
                &trancheOfVariants(data, i, total),
            )?);
        } else if tranches.is_empty() {
            return Err(user(format!("Couldn't find any tranche containing variants with a TruthSensitivity > {}. Are you sure the truth files contain unfiltered variants which overlap the input data?",formatTwoDecimals(target))));
        } else {
            break;
        }
    }
    Ok(tranches)
}

pub(crate) fn findVQSLODTranches(data: &mut [VariantDatum], thresholds: &[f64]) -> Vec<Tranche> {
    let total = countCallsAtTruth(data, f64::NEG_INFINITY);
    data.sort_by(|a, b| doubleCompare(a.lod, b.lod));
    let mut tranches = Vec::with_capacity(thresholds.len());
    for &target in thresholds {
        let mut row = if let Some(i) = data.iter().position(|x| x.lod >= target) {
            trancheOfVariants(data, i, total)
        } else {
            let minLod = data.last().map_or(f64::NEG_INFINITY, |v| v.lod);
            Tranche {
                accessibleTruthSites: total,
                callsAtTruthSites: countCallsAtTruth(data, minLod),
                ..Default::default()
            }
        };
        row.minVQSLod = target;
        tranches.push(row);
    }
    tranches
}
