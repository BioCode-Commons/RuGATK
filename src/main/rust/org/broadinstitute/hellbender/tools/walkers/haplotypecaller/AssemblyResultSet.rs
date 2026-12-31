//! AssemblyResultSet.trimTo for an existing assembly. The graph objects
//! already satisfy the source set's one-result-per-k-mer constraint. Trim
//! only transfers those associations, so the graph type is opaque here.
#![allow(non_snake_case)]
use crate::{
    assembly_region_native::TrimmedRegion,
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    simple_interval::SimpleInterval,
};
use std::collections::HashMap;

fn state(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

pub struct AssemblyResultSet<'a, A> {
    /// Original getHaplotypeList insertion order, including the reference.
    pub haplotypes: &'a [Haplotype],
    pub refHaplotype: Option<&'a Haplotype>,
    pub assemblyResultByHaplotype: &'a HashMap<&'a Haplotype, &'a A>,
    pub fullReferenceWithPadding: Option<&'a [u8]>,
    pub paddedReferenceLoc: Option<&'a SimpleInterval>,
}

pub struct TrimmedHaplotype<'a, A> {
    pub haplotype: Haplotype,
    pub original: &'a Haplotype,
    pub assemblyResult: Option<&'a A>,
}

pub struct TrimmedAssemblyResultSet<'a, 'r, A> {
    haplotypes: Vec<TrimmedHaplotype<'a, A>>,
    refIndex: usize,
    pub regionForGenotyping: &'r TrimmedRegion<'r>,
    pub fullReferenceWithPadding: Option<&'a [u8]>,
    pub paddedReferenceLoc: Option<&'a SimpleInterval>,
    pub variationPresent: bool,
}
impl<'a, A> TrimmedAssemblyResultSet<'a, '_, A> {
    pub fn getHaplotypeList(&self) -> &[TrimmedHaplotype<'a, A>] {
        &self.haplotypes
    }
    pub fn getHaplotypeCount(&self) -> usize {
        self.haplotypes.len()
    }
    pub fn getReferenceHaplotype(&self) -> &Haplotype {
        &self.haplotypes[self.refIndex].haplotype
    }
    pub fn isVariationPresent(&self) -> bool {
        self.variationPresent && self.haplotypes.len() > 1
    }
}
impl<'a, A> AssemblyResultSet<'a, A> {
    pub fn trimTo<'r>(
        &self,
        trimmedAssemblyRegion: &'r TrimmedRegion<'r>,
    ) -> HtsResult<TrimmedAssemblyResultSet<'a, 'r, A>> {
        let originals =
            self.calculateOriginalByTrimmedHaplotypes(&trimmedAssemblyRegion.paddedSpan)?;
        if self.refHaplotype.is_none() {
            return Err(state("refHaplotype is null"));
        }
        let mut haplotypes = Vec::with_capacity(originals.len());
        let mut refIndex = None;
        for (haplotype, original) in originals {
            if haplotype.isReference() && refIndex.replace(haplotypes.len()).is_some() {
                return Err(state(
                    "the assembly-result-set already have a reference haplotype that is different",
                ));
            }
            haplotypes.push(TrimmedHaplotype {
                haplotype,
                original,
                assemblyResult: self.assemblyResultByHaplotype.get(original).copied(),
            });
        }
        // As in the Java method this flag is computed on the untrimmed set.
        let variationPresent = self.haplotypes.iter().any(|h| !h.isReference());
        Ok(TrimmedAssemblyResultSet {
            haplotypes,
            refIndex: refIndex
                .ok_or_else(|| state("missing reference haplotype in the trimmed set"))?,
            regionForGenotyping: trimmedAssemblyRegion,
            fullReferenceWithPadding: self.fullReferenceWithPadding,
            paddedReferenceLoc: self.paddedReferenceLoc,
            variationPresent,
        })
    }
    fn calculateOriginalByTrimmedHaplotypes(
        &self,
        span: &SimpleInterval,
    ) -> HtsResult<Vec<(Haplotype, &'a Haplotype)>> {
        let mut pairs = self.trimDownHaplotypes(span)?;
        // Equal sequences have already collapsed. Keep each original attached
        // during sorting rather than copying it to a second linked map.
        pairs.sort_by(|(a, _), (b, _)| a.SIZE_AND_BASE_ORDER(b));
        Ok(pairs)
    }
    fn trimDownHaplotypes(
        &self,
        span: &SimpleInterval,
    ) -> HtsResult<Vec<(Haplotype, &'a Haplotype)>> {
        let mut originalByTrimmedHaplotypes = HashMap::with_capacity(self.haplotypes.len());
        for original in self.haplotypes {
            if let Some(trimmed) = original.trim(span, true)? {
                if original.isReference() {
                    // A simple replacement retains the old key, and with it
                    // the wrong CIGAR/score if the reference follows an alt.
                    originalByTrimmedHaplotypes.remove(&trimmed);
                    originalByTrimmedHaplotypes.insert(trimmed, original);
                } else {
                    originalByTrimmedHaplotypes
                        .entry(trimmed)
                        .or_insert(original);
                }
            } else if original.isReference() {
                return Err(state("trimming eliminates the reference haplotype"));
            }
        }
        let mut pairs = Vec::with_capacity(originalByTrimmedHaplotypes.len());
        for (mut trimmed, original) in originalByTrimmedHaplotypes {
            if original.isReference() {
                // Rebuilding the reference deliberately resets its k-mer size.
                let mut fixed = Haplotype::new(trimmed.getBases(), true)?;
                fixed.setCigar(trimmed.getCigar().expect("trim always sets the CIGAR"))?;
                fixed.setGenomeLocation(span.clone());
                fixed.setScore(trimmed.getScore());
                fixed.setAlignmentStartHapwrtRef(trimmed.getAlignmentStartHapwrtRef());
                trimmed = fixed;
            }
            pairs.push((trimmed, original));
        }
        Ok(pairs)
    }
}

/// A source haplotype's events belong to its current alignment. As in GATK,
/// an absent event map imposes no overlap restriction.
pub fn makeHaplotypeWithInsertedEvent(
    baseHaplotype: &Haplotype,
    baseEvents: Option<&crate::haplotype_event_map_native::EventMap>,
    refHaplotype: &Haplotype,
    event: &crate::haplotype_event_native::Event,
    haplotypeToReferenceSWParameters: impl Into<ReferenceAlignment> + Copy,
) -> HtsResult<Option<Haplotype>> {
    use crate::{cigar_utils::calculateCigarWithAligner, smith_waterman::OverhangStrategy};
    if baseEvents.is_some_and(|map| {
        map.getEvents().any(|other| {
            event.getContig() == other.getContig()
                && event.getStart() <= other.getEnd()
                && other.getStart() <= event.getEnd()
        })
    }) {
        return Ok(None);
    }
    let Some(mut inserted) =
        baseHaplotype.insertAllele(event.refAllele(), event.altAllele(), event.getStart())?
    else {
        return Ok(None);
    };
    let ReferenceAlignment(costs, sw) = haplotypeToReferenceSWParameters.into();
    let cigar = calculateCigarWithAligner(refHaplotype.getBases(), inserted.getBases(), |r, a| {
        sw.align(r, a, costs, OverhangStrategy::Indel)
            .map_err(|msg| Failure(3, format!("java.lang.IllegalArgumentException: {msg}")))
    })?.ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"java.lang.Iterable.iterator()\" because \"elements\" is null".into()))?;
    inserted.setCigar(&cigar)?;
    if let Some(loc) = refHaplotype.getGenomeLocation() {
        inserted.setGenomeLocation(loc.clone());
    }
    inserted.setAlignmentStartHapwrtRef(refHaplotype.getAlignmentStartHapwrtRef());
    Ok(Some(inserted))
}

use crate::{
    haplotype_event_map_native::{EventMap, HaplotypeAlignment},
    haplotype_event_native::{argument, Event},
    smith_waterman::Parameters,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use std::collections::HashSet;

/// Ordinary assembled haplotypes after force calling. Each input stays
/// borrowed, followed by unique additions in LinkedHashSet insertion order.
pub struct GivenAlleleResult<'a> {
    original: &'a [Haplotype],
    added: Vec<Haplotype>,
    eventMaps: Vec<EventMap>,
    pub variationPresent: bool,
}
impl GivenAlleleResult<'_> {
    pub fn getHaplotypeList(&self) -> impl Iterator<Item = (&Haplotype, &EventMap)> {
        self.original
            .iter()
            .chain(self.added.iter())
            .zip(&self.eventMaps)
    }
    pub fn getVariationEvents(&self) -> Vec<&Event> {
        getAllVariantContexts(&self.eventMaps)
    }
}

fn haplotypeEventComparator(a: &Event, b: &Event) -> std::cmp::Ordering {
    a.getStart()
        .cmp(&b.getStart())
        .then_with(|| a.refAllele().length().cmp(&b.refAllele().length()))
        .then_with(|| a.altAllele().cmp(b.altAllele()))
}

fn getAllVariantContexts(maps: &[EventMap]) -> Vec<&Event> {
    // The TreeSet comparator differs from Event.equals. Stable sorting
    // retains the first event when two different sources compare equal.
    let mut events = maps
        .iter()
        .flat_map(EventMap::getEvents)
        .collect::<Vec<_>>();
    events.sort_by(|a, b| haplotypeEventComparator(a, b));
    events.dedup_by(|a, b| haplotypeEventComparator(a, b).is_eq());
    events
}

/// Event maps are aligned with the input haplotypes, including the reference.
/// The ordered union retains the first event under HAPLOTYPE_EVENT_COMPARATOR.
pub struct VariationEvents {
    maxMnpDistance: i32,
    eventMaps: Vec<EventMap>,
    events: Vec<Event>,
}

impl VariationEvents {
    pub fn eventMaps(&self) -> &[EventMap] {
        &self.eventMaps
    }
    pub fn maxMnpDistance(&self) -> i32 {
        self.maxMnpDistance
    }
    pub fn events(&self) -> &[Event] {
        &self.events
    }
}

fn buildEventMap(
    h: &Haplotype,
    reference: Option<&[u8]>,
    loc: Option<&SimpleInterval>,
    maxMnpDistance: i32,
) -> HtsResult<EventMap> {
    let missing = || Failure(3, "java.lang.NullPointerException".into());
    EventMap::fromHaplotype(
        HaplotypeAlignment {
            bases: h.getBases(),
            cigar: h.getCigar().ok_or_else(missing)?,
            alignmentStartHapwrtRef: h.getAlignmentStartHapwrtRef(),
            collapsed: h.isCollapsed(),
        },
        reference.ok_or_else(missing)?,
        loc.ok_or_else(missing)?,
        maxMnpDistance,
    )
}

fn regenerateVariationEvents<'a>(
    haplotypes: impl Iterator<Item = &'a Haplotype>,
    reference: Option<&[u8]>,
    loc: Option<&SimpleInterval>,
    maxMnpDistance: i32,
) -> HtsResult<VariationEvents> {
    if maxMnpDistance < 0 {
        return Err(argument("maxMnpDistance may not be negative."));
    }
    let eventMaps = haplotypes
        .map(|h| buildEventMap(h, reference, loc, maxMnpDistance))
        .collect::<HtsResult<Vec<_>>>()?;
    let events = getAllVariantContexts(&eventMaps)
        .into_iter()
        .cloned()
        .collect();
    Ok(VariationEvents {
        maxMnpDistance,
        eventMaps,
        events,
    })
}

impl<A> AssemblyResultSet<'_, A> {
    pub fn getVariationEvents(&self, maxMnpDistance: i32) -> HtsResult<VariationEvents> {
        regenerateVariationEvents(
            self.haplotypes.iter(),
            self.fullReferenceWithPadding,
            self.paddedReferenceLoc,
            maxMnpDistance,
        )
    }
}

impl<A> TrimmedAssemblyResultSet<'_, '_, A> {
    pub fn getVariationEvents(&self, maxMnpDistance: i32) -> HtsResult<VariationEvents> {
        regenerateVariationEvents(
            self.haplotypes.iter().map(|h| &h.haplotype),
            self.fullReferenceWithPadding,
            self.paddedReferenceLoc,
            maxMnpDistance,
        )
    }
}

fn isSymbolic(a: &Allele) -> bool {
    a == &Allele::NO_CALL || a.getDisplayBases() == b"-" || a == &Allele::SPAN_DEL || a.isSymbolic()
}

impl<'a, A> AssemblyResultSet<'a, A> {
    /// Insert given alleles into fresh ordinary (non-PD) haplotypes, with
    /// no debug output. None means Java returned before even inspecting the
    /// source. A nonempty input refreshes maps at the given maxMnpDistance.
    pub fn addGivenAlleles(
        &self,
        givenAlleles: &[Event],
        maxMnpDistance: i32,
        haplotypeToReferenceSWParameters: impl Into<ReferenceAlignment> + Copy,
    ) -> HtsResult<Option<GivenAlleleResult<'a>>> {
        const NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO: usize = 5;
        if givenAlleles.is_empty() {
            return Ok(None);
        }
        if maxMnpDistance < 0 {
            return Err(argument("maxMnpDistance may not be negative."));
        }
        let missing = || Failure(3, "java.lang.NullPointerException".into());
        let build = |h: &Haplotype| {
            buildEventMap(
                h,
                self.fullReferenceWithPadding,
                self.paddedReferenceLoc,
                maxMnpDistance,
            )
        };
        let mut eventMaps = self
            .haplotypes
            .iter()
            .map(build)
            .collect::<HtsResult<Vec<_>>>()?;
        let assembled = getAllVariantContexts(&eventMaps)
            .into_iter()
            .collect::<HashSet<_>>();

        // Double.compare canonicalizes all NaNs and distinguishes signed zero.
        let score = |h: &Haplotype| {
            if h.getScore().is_nan() {
                f64::NAN
            } else {
                h.getScore()
            }
        };
        let mut baseHaplotypes = self.haplotypes.iter().zip(&eventMaps).collect::<Vec<_>>();
        baseHaplotypes.sort_by(|(a, _), (b, _)| {
            b.isReference()
                .cmp(&a.isReference())
                .then_with(|| score(b).total_cmp(&score(a)))
        });
        baseHaplotypes.truncate(NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO);

        // Both membership tests and the list of sources are snapshots. In
        // particular an insertion does not become a source for the next one.
        let original = self.haplotypes.iter().collect::<HashSet<_>>();
        let mut added = HashMap::new();
        for given in givenAlleles {
            if assembled.contains(given) || isSymbolic(given.altAllele()) {
                continue;
            }
            for &(base, events) in &baseHaplotypes {
                if let Some(inserted) = makeHaplotypeWithInsertedEvent(
                    base,
                    Some(events),
                    self.refHaplotype.ok_or_else(missing)?,
                    given,
                    haplotypeToReferenceSWParameters,
                )? {
                    if !original.contains(&inserted) {
                        let next = added.len();
                        added.entry(inserted).or_insert(next);
                    }
                }
            }
        }
        let mut additions = added.into_iter().collect::<Vec<_>>();
        additions.sort_unstable_by_key(|(_, order)| *order);
        let added = additions.into_iter().map(|(h, _)| h).collect::<Vec<_>>();
        // regenerateVariationEvents uses the very same alignment, reference
        // and maxMnpDistance for unchanged inputs, so retain those maps.
        for h in &added {
            eventMaps.push(build(h)?);
        }
        let variationPresent =
            !added.is_empty() || self.haplotypes.iter().any(|h| !h.isReference());
        Ok(Some(GivenAlleleResult {
            original: self.haplotypes,
            added,
            eventMaps,
            variationPresent,
        }))
    }
}

/// The event set used by HaplotypeCallerEngine.callRegion for trimming.
/// Bad events only exclude assembled events. Both pileup and given alleles
/// are then added, in that order, with the TreeSet comparator. With the
/// ordinary empty inputs, reuse the existing ordered event slice.
pub fn allVariationEvents<'a>(
    assembled: &'a [Event],
    goodPileupEvents: &[Event],
    badPileupEvents: &HashSet<Event>,
    givenAlleles: &[Event],
) -> std::borrow::Cow<'a, [Event]> {
    use std::borrow::Cow;
    if goodPileupEvents.is_empty() && badPileupEvents.is_empty() && givenAlleles.is_empty() {
        return Cow::Borrowed(assembled);
    }
    let mut events = assembled
        .iter()
        .filter(|e| !badPileupEvents.contains(*e))
        .chain(goodPileupEvents)
        .chain(givenAlleles)
        .cloned()
        .collect::<Vec<_>>();
    events.sort_by(haplotypeEventComparator);
    events.dedup_by(|a, b| haplotypeEventComparator(a, b).is_eq());
    Cow::Owned(events)
}

impl<'a> AssemblyResultSet<'a, ()> {
    /// The ordinary sequence-graph branch calls add(h), not add(h, result).
    /// Its associations remain empty even when a variant was discovered.
    pub(crate) fn fromSequenceGraph(
        haplotypes: &'a [Haplotype],
        refHaplotype: &'a Haplotype,
        fullReferenceWithPadding: Option<&'a [u8]>,
        paddedReferenceLoc: Option<&'a SimpleInterval>,
    ) -> Self {
        use std::sync::LazyLock;
        static EMPTY: LazyLock<HashMap<&'static Haplotype, &'static ()>> =
            LazyLock::new(HashMap::new);
        Self {
            haplotypes,
            refHaplotype: Some(refHaplotype),
            assemblyResultByHaplotype: &EMPTY,
            fullReferenceWithPadding,
            paddedReferenceLoc,
        }
    }
}

/// A contiguous list for the native likelihood calculators. The original
/// region remains with the caller so its trimmed reads can be filtered
/// independently without cloning either the reads or the haplotypes.
pub struct GenotypingAssembly {
    haplotypes: Vec<Haplotype>,
    refIndex: usize,
    variationPresent: bool,
    eventMaps: Option<Vec<EventMap>>,
    preRemovalEvents: Option<Vec<Event>>,
    lastMaxMnpDistanceUsed: i32,
}

impl GenotypingAssembly {
    pub fn getHaplotypeList(&self) -> &[Haplotype] {
        &self.haplotypes
    }
    pub fn getReferenceHaplotype(&self) -> &Haplotype {
        &self.haplotypes[self.refIndex]
    }
    pub fn isVariationPresent(&self) -> bool {
        self.variationPresent && self.haplotypes.len() > 1
    }
    pub fn getHaplotypeCount(&self) -> usize {
        self.haplotypes.len()
    }
    pub fn eventMaps(&self) -> Option<&[EventMap]> {
        self.eventMaps.as_deref()
    }
}

impl TrimmedAssemblyResultSet<'_, '_, ()> {
    /// Complete ordinary sequence-graph trimming. This consumes the
    /// correspondence to untrimmed haplotypes after trimTo has transferred
    /// the reference and ordering. The original assembly remains unchanged.
    pub fn addGivenAlleles(
        self,
        givenAlleles: &[Event],
        maxMnpDistance: i32,
        haplotypeToReferenceSWParameters: impl Into<ReferenceAlignment> + Copy,
    ) -> HtsResult<GenotypingAssembly> {
        self.addGivenAllelesWithPreparation(givenAlleles, maxMnpDistance, haplotypeToReferenceSWParameters, |_| Ok(()))
    }

    /// Mutect2 removes bad haplotypes before introducing forced alleles,
    /// whereas HaplotypeCaller does this after introducing them.
    pub(crate) fn addGivenAllelesWithPreparation(
        self,
        givenAlleles: &[Event],
        maxMnpDistance: i32,
        haplotypeToReferenceSWParameters: impl Into<ReferenceAlignment> + Copy,
        prepare: impl FnOnce(&mut GenotypingAssembly) -> HtsResult<()>,
    ) -> HtsResult<GenotypingAssembly> {
        let mut result = GenotypingAssembly {
            haplotypes: self.haplotypes.into_iter().map(|h| h.haplotype).collect(),
            refIndex: self.refIndex,
            variationPresent: self.variationPresent,
            eventMaps: None,
            preRemovalEvents: None,
            lastMaxMnpDistanceUsed: maxMnpDistance,
        };
        prepare(&mut result)?;
        if !givenAlleles.is_empty() {
            let source = AssemblyResultSet::fromSequenceGraph(
                &result.haplotypes,
                result.getReferenceHaplotype(),
                self.fullReferenceWithPadding,
                self.paddedReferenceLoc,
            );
            if let Some(given) = source.addGivenAlleles(
                givenAlleles,
                maxMnpDistance,
                haplotypeToReferenceSWParameters,
            )? {
                let GivenAlleleResult {
                    added,
                    eventMaps,
                    variationPresent,
                    ..
                } = given;
                result.haplotypes.extend(added);
                result.eventMaps = Some(eventMaps);
                result.variationPresent = variationPresent;
            }
        }
        Ok(result)
    }
}

#[path = "AssemblyResultSet/pileup.rs"]
mod pileup;
pub use pileup::HAPLOTYPE_DELETION_WARNING;

/// Carry the selected kernel through forced alleles and pileup events.
#[derive(Clone, Copy)]
pub struct ReferenceAlignment(pub Parameters, pub crate::smith_waterman::Implementation);
impl From<Parameters> for ReferenceAlignment {
    fn from(p: Parameters) -> Self {
        Self(p, Default::default())
    }
}
