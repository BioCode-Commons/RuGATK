//! Ordinary fixed-sequence graph branch of AssemblyResultSet after trimming.
//! The reference, padded coordinates and pileup reads still belong to the
//! untrimmed assembly.
use super::*;
use crate::{
    assembly_based_caller_utils_native::{filterPileupHaplotypes, getKmerReadCounts},
    pileup_detection_argument_collection::PileupDetectionArgumentCollection as Args,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::cmp::Ordering;

pub const HAPLOTYPE_DELETION_WARNING: &str = "Haplotypes from Assembly are being filtered by heuristics from the PileupCaller. This can lead to missing variants. See --pileup-detection-filter-assembly-alt-bad-read-tolerance for more details";

enum BaseHaplotype<'a> {
    Assembled(&'a Haplotype, &'a EventMap),
    Inserted(Haplotype),
}
impl BaseHaplotype<'_> {
    fn haplotype(&self) -> &Haplotype {
        match self {
            Self::Assembled(h, _) => h,
            Self::Inserted(h) => h,
        }
    }
    fn eventMap(&self) -> Option<&EventMap> {
        match self {
            Self::Assembled(_, events) => Some(events),
            Self::Inserted(_) => None,
        }
    }
}

/// TreeSet<Haplotype> uses SimpleAllele.compareTo, not the comparator
/// that selects the initial five high-scoring sources.
fn alleleOrder(a: &Haplotype, b: &Haplotype) -> Ordering {
    b.isReference()
        .cmp(&a.isReference())
        .then_with(|| a.getBases().cmp(b.getBases()))
}

fn withinDistanceOf(event: &Event, other: &Event, distance: i32) -> bool {
    event.getContig() == other.getContig()
        && event.getStart() <= other.getEnd().wrapping_add(distance)
        && event.getEnd() >= other.getStart().wrapping_sub(distance)
}

impl GenotypingAssembly {
    /// Returns whether the caller must emit the upstream one-shot warning.
    /// As in Java, a haplotype with no event map is never removed. In
    /// particular trimTo resets the maps until addGivenAlleles has run.
    pub fn removeHaplotypesWithBadAlleles(
        &mut self,
        badPileupEvents: &HashSet<Event>,
    ) -> HtsResult<bool> {
        if badPileupEvents.is_empty() {
            return Ok(false);
        }
        let Some(maps) = self.eventMaps.as_mut() else {
            return Ok(false);
        };
        let remove: Vec<bool> = maps
            .iter()
            .map(|map| map.getEvents().any(|e| badPileupEvents.contains(e)))
            .collect();
        if !remove.iter().any(|&x| x) {
            return Ok(false);
        }
        if remove[self.refIndex] {
            return Err(state(
                "reference haplotype contains a filtered alternate event",
            ));
        }
        // removeHaplotype does not invalidate AssemblyResultSet.variationEvents.
        // Keep its original union through a same-distance pileup injection.
        self.preRemovalEvents
            .get_or_insert_with(|| getAllVariantContexts(maps).into_iter().cloned().collect());
        let mut flags = remove.iter();
        maps.retain(|_| !*flags.next().unwrap());
        self.refIndex -= remove[..self.refIndex].iter().filter(|&&r| r).count();
        let mut flags = remove.into_iter();
        self.haplotypes.retain(|_| !flags.next().unwrap());
        Ok(true)
    }

    /// The good events are in the iteration order of the Java set. Equal
    /// starts keep that order through the stable sort. Newly inserted
    /// haplotypes immediately become sources for the next allele, but do
    /// not acquire their event maps until the end of the method.
    #[allow(clippy::too_many_arguments)]
    pub fn injectPileupEvents(
        &mut self,
        hardClippedPileupReads: &[SAMRecord],
        args: &Args,
        goodPileupEvents: &[Event],
        fullReferenceWithPadding: &[u8],
        paddedReferenceLoc: &SimpleInterval,
        maxMnpDistance: i32,
        haplotypeToReferenceSWParameters: impl Into<ReferenceAlignment> + Copy,
    ) -> HtsResult<()> {
        if goodPileupEvents.is_empty() {
            return Ok(());
        }
        if maxMnpDistance < 0 {
            return Err(argument("maxMnpDistance may not be negative."));
        }
        if args.debugPileupStdout {
            return Err(Failure(3,"java.lang.UnsupportedOperationException: pileup injection debug output is not available".into()));
        }
        let build = |h: &Haplotype| {
            buildEventMap(
                h,
                Some(fullReferenceWithPadding),
                Some(paddedReferenceLoc),
                maxMnpDistance,
            )
        };
        if self.eventMaps.is_none() || self.lastMaxMnpDistanceUsed != maxMnpDistance {
            self.eventMaps = Some(
                self.haplotypes
                    .iter()
                    .map(build)
                    .collect::<HtsResult<_>>()?,
            );
            self.preRemovalEvents = None;
            self.lastMaxMnpDistanceUsed = maxMnpDistance;
        }
        let maps = self.eventMaps.as_ref().expect("initialized above");
        let assembled = self
            .preRemovalEvents
            .as_ref()
            .map(|v| v.iter().collect::<Vec<_>>())
            .unwrap_or_else(|| getAllVariantContexts(maps));
        let assembledIndels = assembled
            .iter()
            .copied()
            .filter(|e| e.isIndel())
            .collect::<Vec<_>>();
        let reference = self.getReferenceHaplotype();
        let mut sources = self
            .haplotypes
            .iter()
            .zip(maps)
            .map(|(h, m)| BaseHaplotype::Assembled(h, m))
            .collect::<Vec<_>>();
        let score = |h: &Haplotype| {
            if h.getScore().is_nan() {
                f64::NAN
            } else {
                h.getScore()
            }
        };
        sources.sort_by(|a, b| {
            let (a, b) = (a.haplotype(), b.haplotype());
            b.isReference()
                .cmp(&a.isReference())
                .then_with(|| score(b).total_cmp(&score(a)))
        });
        sources.truncate(5);
        sources.sort_by(|a, b| alleleOrder(a.haplotype(), b.haplotype()));
        sources.dedup_by(|a, b| alleleOrder(a.haplotype(), b.haplotype()).is_eq());

        let counts = getKmerReadCounts(hardClippedPileupReads, args.filteringKmerSize)?;
        let mut good = goodPileupEvents.iter().collect::<Vec<_>>();
        good.sort_by_key(|e| e.getStart());
        for event in good {
            if !event.isIndel()
                && assembledIndels
                    .iter()
                    .any(|indel| withinDistanceOf(event, indel, args.snpAdjacentToAssemblyIndel))
            {
                continue;
            }
            if assembled.contains(&event) || isSymbolic(event.altAllele()) {
                continue;
            }
            let mut newHaplotypes = Vec::new();
            for base in &sources {
                if let Some(h) = makeHaplotypeWithInsertedEvent(
                    base.haplotype(),
                    base.eventMap(),
                    reference,
                    event,
                    haplotypeToReferenceSWParameters,
                )? {
                    if !newHaplotypes.contains(&h) {
                        newHaplotypes.push(h);
                    }
                }
            }
            let passing = filterPileupHaplotypes(
                newHaplotypes,
                &counts,
                args.numHaplotypesToIterate,
                args.filteringKmerSize,
            )?;
            for h in passing {
                if let Err(idx) = sources.binary_search_by(|base| alleleOrder(base.haplotype(), &h))
                {
                    sources.insert(idx, BaseHaplotype::Inserted(h));
                }
            }
        }
        let mut additions = Vec::new();
        for base in sources {
            if let BaseHaplotype::Inserted(h) = base {
                if !self.haplotypes.contains(&h) {
                    let map = build(&h)?;
                    additions.push((h, map));
                }
            }
        }
        // Original alignments and reference have not changed. Reuse their
        // maps and append the newly generated maps in identical order.
        let maps = self.eventMaps.as_mut().expect("initialized above");
        for (h, map) in additions {
            self.haplotypes.push(h);
            maps.push(map);
        }
        self.preRemovalEvents = None;
        self.variationPresent = self.haplotypes.iter().any(|h| !h.isReference());
        Ok(())
    }
}
