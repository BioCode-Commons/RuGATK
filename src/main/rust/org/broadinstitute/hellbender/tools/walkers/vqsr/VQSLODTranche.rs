//! Read and gather scattered VQSLOD tranches in the GATK 4.7.0.0 iteration order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    tranche::{doubleCompare, Tranche},
    truth_sensitivity_tranche::TruthSensitivityTranche,
};
#[path = "VQSLODTranche/native.rs"]
pub(crate) mod native;
use std::{cmp::Ordering, collections::BTreeMap};
#[derive(Clone, Copy, Debug)]
pub(crate) struct Lod(pub(crate) f64);
impl PartialEq for Lod {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o).is_eq()
    }
}
impl Eq for Lod {}
impl Ord for Lod {
    fn cmp(&self, o: &Self) -> Ordering {
        doubleCompare(self.0, o.0)
    }
}
impl PartialOrd for Lod {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
pub(crate) fn mergeAndConvertTrancheGroup(rows: &[Tranche]) -> HtsResult<Tranche> {
    let mut merged = Tranche {
        minVQSLod: rows[0].minVQSLod,
        ..Default::default()
    };
    let (mut kt, mut kv, mut nt, mut nv) = (0.0, 0.0, 0.0, 0.0);
    for t in rows {
        if t.minVQSLod != merged.minVQSLod {
            return Err(Failure(3,"java.lang.IllegalStateException: Scattered tranches do not contain the same VQSLODs".into()));
        }
        merged.numKnown = merged.numKnown.wrapping_add(t.numKnown);
        let k = t.knownTiTv * t.numKnown as f64 / (1.0 + t.knownTiTv);
        kt += k;
        kv += t.numKnown as f64 - k;
        merged.numNovel = merged.numNovel.wrapping_add(t.numNovel);
        let n = t.novelTiTv * t.numNovel as f64 / (1.0 + t.novelTiTv);
        nt += n;
        nv += t.numNovel as f64 - n;
        merged.accessibleTruthSites = merged
            .accessibleTruthSites
            .wrapping_add(t.accessibleTruthSites);
        merged.callsAtTruthSites = merged.callsAtTruthSites.wrapping_add(t.callsAtTruthSites);
    }
    merged.knownTiTv = kt / kv;
    merged.novelTiTv = nt / nv;
    if merged.numKnown < 0 || merged.numNovel < 0 {
        merged.validate(Some(&format!("gathered{}", merged.minVQSLod)))?;
    }
    Ok(merged)
}
fn mergeAndConvertTranchesWith(
    groups: &BTreeMap<Lod, Vec<Tranche>>,
    levels: &mut [f64],
    no_element: impl Fn(i32) -> Failure,
    mut make: impl FnMut(f64, &Tranche, i32) -> HtsResult<TruthSensitivityTranche>,
) -> HtsResult<Vec<TruthSensitivityTranche>> {
    let merged = groups
        .values()
        .rev()
        .map(|g| mergeAndConvertTrancheGroup(g))
        .collect::<HtsResult<Vec<_>>>()?;
    levels.sort_by(|a, b| doubleCompare(*a, *b));
    let mut levels = levels.iter();
    let mut target = *levels.next().ok_or_else(|| no_element(148))?;
    let mut rows = merged.iter().peekable();
    let mut current = rows.next().ok_or_else(|| no_element(152))?;
    let mut delta = 100.0;
    let mut result = Vec::new();
    while let Some(next) = rows.next() {
        let prev = current;
        current = next;
        let prev_delta = delta;
        delta = (target - current.getTruthSensitivity() * 100.0).abs();
        if delta > prev_delta {
            result.push(make(target, prev, 162)?);
            let Some(new_target) = levels.next() else {
                break;
            };
            target = *new_target;
            delta = (target - current.getTruthSensitivity() * 100.0).abs();
        }
        if rows.peek().is_none() {
            result.push(make(target, current, 172)?);
        }
    }
    Ok(result)
}
// The file's model is parsed by Mode.valueOf, independently of Barclay's --mode.
