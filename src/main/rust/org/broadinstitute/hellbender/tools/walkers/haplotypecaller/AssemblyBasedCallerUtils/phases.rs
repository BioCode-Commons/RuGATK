//! Call-to-haplotype membership and phasing decisions, shared by the two adapters.
use std::collections::BTreeSet;

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhaseGroup {
    PHASE_01,
    PHASE_10,
}
impl PhaseGroup {
    pub fn getDescription(self) -> &'static str {
        match self {
            Self::PHASE_01 => "0|1",
            Self::PHASE_10 => "1|0",
        }
    }
    pub fn getAltAlleleIndex(self) -> i32 {
        i32::from(self == Self::PHASE_01)
    }
    fn opposite(self) -> Self {
        match self {
            Self::PHASE_01 => Self::PHASE_10,
            Self::PHASE_10 => Self::PHASE_01,
        }
    }
}

/// Haplotype IDs index the called set in its JDK traversal order. The call
/// keys retain HTSJDK object equality even if a list repeats a context.
pub struct HaplotypeMapping {
    pub support: Vec<BTreeSet<usize>>,
    pub(super) keys: Vec<usize>,
}
pub type PhaseSetMapping = Vec<Option<(usize, PhaseGroup)>>;

pub fn constructPhaseSetMapping(mapping: &HaplotypeMapping) -> PhaseSetMapping {
    let n = mapping.support.len();
    let total = mapping
        .support
        .iter()
        .flatten()
        .copied()
        .collect::<BTreeSet<_>>()
        .len();
    let mut groups: PhaseSetMapping = vec![None; n];
    let mut next = 0;
    for (i, call) in mapping.support.iter().enumerate().take(n.saturating_sub(1)) {
        if call.is_empty() {
            continue;
        }
        let mut available = call.clone();
        let left = mapping.keys[i];
        for (j, comp) in mapping.support.iter().enumerate().skip(i + 1) {
            if comp.is_empty() {
                continue;
            }
            let right = mapping.keys[j];
            let together = call == comp
                || (call.len() == total && available.is_superset(comp))
                || comp.len() == total;
            if !together && (call.len() + comp.len() != total || !call.is_disjoint(comp)) {
                continue;
            }
            if let Some((group, phase)) = groups[left] {
                if groups[right].is_none() {
                    groups[right] = Some((group, if together { phase } else { phase.opposite() }));
                }
            } else {
                // A previously assigned comparison with an unassigned call
                // means that the collection cannot be consistently phased.
                if groups[right].is_some() {
                    return vec![None; n];
                }
                groups[left] = Some((next, PhaseGroup::PHASE_01));
                groups[right] = Some((
                    next,
                    if together {
                        PhaseGroup::PHASE_01
                    } else {
                        PhaseGroup::PHASE_10
                    },
                ));
                if together {
                    available.retain(|h| comp.contains(h));
                }
                next += 1;
            }
        }
    }
    mapping.keys.iter().map(|&key| groups[key]).collect()
}
