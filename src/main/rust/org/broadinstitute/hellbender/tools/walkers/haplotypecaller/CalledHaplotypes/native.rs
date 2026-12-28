//! Variant calls and the distinct assembly haplotypes supporting them.
#![allow(non_snake_case)]

use crate::{
    assembly_based_caller_utils_native::{phaseCalls, ActiveHaplotype},
    failure::{Failure, HtsResult},
    haplotype_event_map_native::EventMap,
    haplotype_native::Haplotype,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet,
};

/// An ordinary assembled haplotype after buildEventMapsForHaplotypes.
/// The support set borrows the same objects as the allele mapper.
#[derive(Clone, Copy)]
pub struct MappedHaplotype<'a> {
    pub haplotype: &'a Haplotype,
    events: &'a EventMap,
    hash: i32,
    // The per-region likelihood row belongs to this mapper only. It is
    // never part of Java equality, hashing, or the order of the support set.
    likelihoodIndex: u32,
}
impl<'a> MappedHaplotype<'a> {
    pub fn new(haplotype: &'a Haplotype, events: &'a EventMap) -> Self {
        // Arrays.hashCode(byte[]). The immutable borrow keeps it valid for
        // every variant in this assembly, even after insertion in the set.
        let hash = haplotype.hashCode();
        Self {
            haplotype,
            events,
            hash,
            likelihoodIndex: u32::MAX,
        }
    }

    pub(crate) fn withLikelihoodIndex(mut self, index: usize) -> Self {
        self.likelihoodIndex = u32::try_from(index).unwrap_or(u32::MAX);
        self
    }

    pub(crate) fn indexIn(&self, source: &[Self]) -> Option<usize> {
        let index = self.likelihoodIndex as usize;
        if source.get(index).is_some_and(|h| std::ptr::eq(h, self)) {
            return Some(index);
        }
        // Preserve identity lookup for unindexed or reordered inputs.
        source.iter().position(|h| std::ptr::eq(h, self))
    }
}

impl ActiveHaplotype for MappedHaplotype<'_> {
    fn getEventMap(&self) -> &EventMap {
        self.events
    }
}

impl JavaHash for MappedHaplotype<'_> {
    fn java_hash(&self) -> i32 {
        self.hash
    }
}
impl JavaEq for MappedHaplotype<'_> {
    fn java_equals(&self, rhs: &Self) -> bool {
        std::ptr::eq(self.haplotype, rhs.haplotype) || self.haplotype == rhs.haplotype
    }
}

fn unsupported(error: impl std::fmt::Display) -> Failure {
    Failure(69, format!("Haplotype HashSet: {error}"))
}

pub struct CalledHaplotypeSet<'a> {
    set: HashSet<MappedHaplotype<'a>>,
}
impl Default for CalledHaplotypeSet<'_> {
    fn default() -> Self {
        Self {
            set: HashSet::new(),
        }
    }
}
impl<'a> CalledHaplotypeSet<'a> {
    /// Add support in the order of the untrimmed call's alleles. The
    /// annotation step can crop the reference and alternates, so the
    /// annotated site cannot be used as the lookup key.
    pub fn addAll(
        &mut self,
        callAlleles: &[Allele],
        alleleMapper: &[(Allele, Vec<&MappedHaplotype<'a>>)],
    ) -> HtsResult<()> {
        for allele in callAlleles {
            if let Some((_, group)) = alleleMapper.iter().find(|(a, _)| a == allele) {
                self.addGroup(group)?;
            }
        }
        Ok(())
    }

    pub(crate) fn addGroup(&mut self, group: &[&MappedHaplotype<'a>]) -> HtsResult<()> {
        for &&haplotype in group {
            self.set.add(haplotype).map_err(unsupported)?;
        }
        Ok(())
    }

    fn ordered(&self) -> HtsResult<Vec<MappedHaplotype<'a>>> {
        Ok(self.set.iter().map_err(unsupported)?.copied().collect())
    }
}

pub struct CalledHaplotypes<'a> {
    calls: Vec<VariantContext>,
    calledHaplotypes: Vec<MappedHaplotype<'a>>,
}

impl<'a> CalledHaplotypes<'a> {
    fn new(
        calls: Vec<VariantContext>,
        calledHaplotypes: Vec<MappedHaplotype<'a>>,
    ) -> HtsResult<Self> {
        // Owned lists and immutable haplotype references preclude Java nulls.
        if calls.is_empty() != calledHaplotypes.is_empty() {
            let callText = calls
                .iter()
                .map(|vc| {
                    vc.toString()
                        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))
                })
                .collect::<HtsResult<Vec<_>>>()?
                .join(", ");
            let hapText = calledHaplotypes
                .iter()
                .map(|h| String::from_utf8_lossy(h.haplotype.getBases()))
                .collect::<Vec<_>>()
                .join(", ");
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Calls and calledHaplotypes should both be empty or both not but got calls=[{callText}] calledHaplotypes=[{hapText}]")));
        }
        Ok(Self {
            calls,
            calledHaplotypes,
        })
    }

    /// End of HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods.
    pub fn finish(
        calls: Vec<VariantContext>,
        supporting: CalledHaplotypeSet<'a>,
        doPhysicalPhasing: bool,
    ) -> HtsResult<Self> {
        let ordered = supporting.ordered()?;
        let calls = if doPhysicalPhasing {
            let maps = ordered.iter().map(|h| Some(h.events)).collect::<Vec<_>>();
            phaseCalls(calls, &maps)?
        } else {
            calls
        };
        Self::new(calls, ordered)
    }

    pub fn getCalls(&self) -> &[VariantContext] {
        &self.calls
    }
    /// Non-reference-confidence callers can transfer the completed calls
    /// directly to the writer after releasing the haplotype support.
    pub(crate) fn intoCalls(self) -> Vec<VariantContext> {
        self.calls
    }
    pub fn getCalledHaplotypes(&self) -> &[MappedHaplotype<'a>] {
        &self.calledHaplotypes
    }
}
