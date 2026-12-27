//! PD haplotype construction after the event branches have been selected.
//! Inputs are ordered, minimal events from a single local assembly region.
#![allow(non_snake_case)]
use crate::{
    cigar_builder::CigarBuilder,
    cigar_utils::CigarElement,
    clipping_op_native::converted,
    failure::{Failure, HtsResult},
    partially_determined_haplotype::PartiallyDeterminedHaplotype as PD,
    pileup_based_alleles::PileupEvent as Event,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{Cigar, CigarOperator},
    variant::variantcontext::Allele,
};
use rupicard_jdk::java::lang::object::JavaEq;

/// These fields come from the already assembled, contiguous reference.
pub struct ReferenceHaplotype<'a> {
    pub allele: &'a Allele,
    pub location: &'a SimpleInterval,
    pub cigar: &'a Cigar,
    pub alignmentStartHapwrtRef: i32,
}

fn isSNP(e: &Event) -> bool {
    e.reference.length() == 1 && e.alternate.length() == 1
}

fn dragenStart(e: &Event) -> f64 {
    let adjust = if !e.isIndel() {
        0.0
    } else if e.reference.length() > 1 && e.alternate.length() == 1 {
        1.0
    } else {
        0.5
    };
    f64::from(e.start) + adjust
}

pub fn eventsOverlapForPDHapsCode(e1: &Event, e2: &Event) -> bool {
    if e1.contig != e2.contig {
        return false;
    }
    let end = |e: &Event| {
        f64::from(e.getEnd())
            + if e.reference.length() == 1 && e.alternate.length() > 1 {
                0.5
            } else {
                0.0
            }
    };
    !(dragenStart(e1) > end(e2) || dragenStart(e2) > end(e1))
}

fn actualStartExcludingInitialIndelBase(e: &Event) -> i32 {
    e.start.wrapping_add(i32::from(e.isIndel()))
}

fn basesAfterFirst(allele: &Allele) -> HtsResult<&[u8]> {
    allele
        .getBases()
        .get(1..)
        .ok_or_else(|| exception("java.lang.IllegalArgumentException", "1 > 0"))
}

fn add(cigar: &mut CigarBuilder, length: i32, op: CigarOperator) -> HtsResult<()> {
    if length < 0 {
        return Err(exception("java.lang.IllegalArgumentException",
            format!("Cigar element being constructed with negative length: {length} and operation: {op:?}")));
    }
    cigar.add(CigarElement {
        length,
        operator: op.enumToCharacter(),
        consumes_read_bases: op.consumesReadBases(),
        consumes_reference_bases: op.consumesReferenceBases(),
    })
}

fn formatEvent(e: &Event) -> String {
    let pos = if e.start == e.getEnd() {
        e.start.to_string()
    } else {
        format!("{}-{}", e.start, e.getEnd())
    };
    format!(
        "[Event @ {}:{pos}, {}->{}, null]",
        e.contig,
        e.reference.toString(),
        e.alternate.toString()
    )
}

fn outOfOrder(event: &Event, events: &[Event]) -> Failure {
    // The PD event list contains alleles without attributes.
    let list = events
        .iter()
        .map(formatEvent)
        .collect::<Vec<_>>()
        .join(", ");
    exception(
        "java.lang.IllegalStateException",
        format!(
            "Event {} is out of order in PD event list: [{list}].",
            formatEvent(event)
        ),
    )
}

fn put(dst: &mut Vec<u8>, src: &[u8], limit: usize) -> HtsResult<()> {
    if src.len() > limit - dst.len() {
        return Err(exception("java.nio.BufferOverflowException", ""));
    }
    dst.extend_from_slice(src);
    Ok(())
}
fn zeros(dst: &mut Vec<u8>, len: i32, limit: usize) -> HtsResult<()> {
    if len < 0 {
        return Err(exception(
            "java.lang.NegativeArraySizeException",
            len.to_string(),
        ));
    }
    let len = len as usize;
    if len > limit - dst.len() {
        return Err(exception("java.nio.BufferOverflowException", ""));
    }
    dst.resize(dst.len() + len, 0);
    Ok(())
}

pub fn createNewPDHaplotypeFromEvents(
    refHap: ReferenceHaplotype<'_>,
    determinedEvents: Vec<Event>,
    determinedLocus: i32,
    constituentEvents: Vec<Event>,
    allEventsAtDeterminedLocus: &[Event],
) -> HtsResult<PD> {
    if !refHap.allele.isReference() || refHap.cigar.numCigarElements() != 1 {
        return Err(exception(
            "java.lang.IllegalStateException",
            "This is not a valid base haplotype for construction",
        ));
    }
    let refIsDetermined = determinedEvents.is_empty();
    let refStart = refHap.location.getStart();
    let mut lastPositionAdded = refStart;
    let reference = refHap.allele.getBases();
    let mut runningCigar = CigarBuilder::new(false);
    let upper = constituentEvents
        .iter()
        .fold(refHap.allele.length(), |n, e| {
            n.wrapping_add(e.reference.length().max(e.alternate.length()) - 1)
        });
    let limit = usize::try_from(upper).map_err(|_| {
        exception(
            "java.lang.IllegalArgumentException",
            format!("capacity < 0: ({upper} < 0)"),
        )
    })?;
    let mut newHapBases = Vec::with_capacity(limit);
    let mut pdBytes = Vec::with_capacity(limit);
    let mut lastEventWasSnp = false;
    let idx = |offset: i32| (offset.max(0) as usize).min(reference.len());
    for event in &constituentEvents {
        let actualStart = actualStartExcludingInitialIndelBase(event);
        let before = actualStart.wrapping_sub(lastPositionAdded);
        // A second SNP at the same locus extends the existing mask. This
        // precedes the determined-reference skip in the Java implementation.
        if before == -1 && isSNP(event) && lastEventWasSnp {
            let mask = PD::getPDBytesForHaplotypes(&event.reference, &event.alternate)?[0];
            let previous = pdBytes
                .last_mut()
                .ok_or_else(|| exception("java.lang.IndexOutOfBoundsException", ""))?;
            *previous |= mask;
            continue;
        } else if event.start == determinedLocus && refIsDetermined {
            continue;
        }
        if before < 0 {
            return Err(outOfOrder(event, &constituentEvents));
        }
        let r = &event.reference;
        let a = &event.alternate;
        let diff = a.length().wrapping_sub(r.length());
        let insertion = diff > 0;
        let selected = determinedEvents.iter().any(|d| event.java_equals(d));
        add(&mut runningCigar, before, CigarOperator::M)?;
        if isSNP(event) {
            let op = if refIsDetermined || !selected {
                CigarOperator::M
            } else {
                CigarOperator::X
            };
            add(&mut runningCigar, r.length(), op)?;
        } else if selected {
            let len = if insertion && refIsDetermined {
                0
            } else {
                a.length().max(r.length()) - 1
            };
            let op = if insertion {
                CigarOperator::I
            } else if refIsDetermined {
                CigarOperator::M
            } else {
                CigarOperator::D
            };
            add(&mut runningCigar, len, op)?;
        } else {
            add(
                &mut runningCigar,
                diff.wrapping_abs(),
                if insertion {
                    CigarOperator::I
                } else {
                    CigarOperator::M
                },
            )?;
        }
        let from = idx(lastPositionAdded.wrapping_sub(refStart));
        let to = idx(actualStart.wrapping_sub(refStart));
        put(
            &mut newHapBases,
            reference.get(from..to).unwrap_or_default(),
            limit,
        )?;
        zeros(&mut pdBytes, before, limit)?;

        let useRef = if selected { refIsDetermined } else { diff <= 0 };
        let (used, other) = if useRef { (r, a) } else { (a, r) };
        let next = if event.isIndel() {
            basesAfterFirst(used)?
        } else {
            used.getBases()
        };
        put(&mut newHapBases, next, limit)?;
        if selected {
            zeros(&mut pdBytes, next.len() as i32, limit)?;
        } else {
            put(
                &mut pdBytes,
                &PD::getPDBytesForHaplotypes(used, other)?,
                limit,
            )?;
        }
        lastPositionAdded = event.getEnd().wrapping_add(1);
        lastEventWasSnp = isSNP(event);
    }

    let from = lastPositionAdded.wrapping_sub(refStart);
    let tail = (reference.len() as i32).wrapping_sub(from);
    put(&mut newHapBases, &reference[idx(from)..], limit)?;
    zeros(&mut pdBytes, tail, limit)?;
    add(&mut runningCigar, tail, CigarOperator::M)?;
    let cigar = converted(Ok(runningCigar.make()?))?;
    let base = Allele::new(newHapBases, false).map_err(|e| exception(e.className(), e))?;
    PD::new(
        &base,
        refHap.location.clone(),
        pdBytes,
        constituentEvents,
        determinedEvents,
        &cigar,
        determinedLocus,
        allEventsAtDeterminedLocus,
        refHap.alignmentStartHapwrtRef,
    )
}

use crate::{small_bit_set::SmallBitSet, variant_walker_base_native::internal};
use rupicard_jdk::java::util::hash_set::HashSet as JavaSet;
use std::rc::Rc;

pub const MAX_VAR_IN_EVENT_GROUP: usize = 17;

fn haplotypeSnpFirst(a: &Event, b: &Event) -> std::cmp::Ordering {
    a.start
        .cmp(&b.start)
        .then_with(|| a.reference.length().cmp(&b.reference.length()))
        .then_with(|| a.alternate.length().cmp(&b.alternate.length()))
        .then_with(|| a.alternate.cmp(&b.alternate))
}

pub type EventSets<'a> = Rc<[Vec<&'a Event>]>;

/// Every group borrows immutable events from one assembly. Iteration within a
/// returned set matches the JDK HashSet built by Collectors.toSet().
pub struct EventGroup<'a> {
    eventsInOrder: Vec<&'a Event>,
    allowedSubsets: Vec<u64>,
    cachedEventSets: Option<EventSets<'a>>,
}

impl<'a> EventGroup<'a> {
    pub fn new(events: &'a [Event], mutexPairsAndTrios: &[Vec<Event>]) -> HtsResult<Self> {
        if events.len() > MAX_VAR_IN_EVENT_GROUP {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!("Too many events ({}) for populating bitset.", events.len()),
            ));
        }
        let mut ordered: Vec<_> = events.iter().collect();
        ordered.sort_by(|a, b| haplotypeSnpFirst(a, b));
        for (i, e) in ordered.iter().enumerate() {
            if let Some(j) = ordered[..i].iter().position(|p| p.java_equals(e)) {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Multiple entries with same key: {}={i} and {}={j}",
                        formatEvent(e),
                        formatEvent(e)
                    ),
                ));
            }
        }
        let mut result = Self {
            eventsInOrder: ordered,
            allowedSubsets: vec![0; (1usize << events.len()).div_ceil(64)],
            cachedEventSets: None,
        };
        let mut overlapping = Vec::new();
        for mutex in mutexPairsAndTrios {
            if let [a, b] = mutex.as_slice() {
                if a.start == b.start && isSNP(a) && isSNP(b) {
                    continue;
                }
            }
            let mut indices = SmallBitSet::new();
            let mut missing = false;
            for event in mutex {
                if let Some(i) = result.index(event) {
                    indices.add(i);
                } else {
                    missing = true;
                }
            }
            if indices.isEmpty() {
                continue;
            }
            if missing {
                let names = mutex.iter().map(formatEvent).collect::<Vec<_>>().join(", ");
                return Err(exception("java.lang.IllegalStateException",format!(
                    "Mutex group [{names}] only partially overlaps event group org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PartiallyDeterminedHaplotypeComputationEngine$EventGroup")));
            }
            overlapping.push(indices);
        }
        result.computeAllowedSubsets(&overlapping);
        Ok(result)
    }

    fn index(&self, event: &Event) -> Option<i32> {
        self.eventsInOrder
            .iter()
            .position(|&e| e.java_equals(event))
            .map(|i| i as i32)
    }

    fn computeAllowedSubsets(&mut self, mutexes: &[SmallBitSet]) {
        if self.size() < 2 {
            return;
        }
        let mut subset = SmallBitSet::new();
        subset.increment();
        while !subset.hasElementGreaterThan(self.size()) {
            if !mutexes.iter().any(|m| subset.contains(m)) {
                let i = subset.index() as usize;
                self.allowedSubsets[i / 64] |= 1u64 << (i % 64);
            }
            subset.increment();
        }
    }

    fn overlapSet(&self, events: &[Event]) -> HtsResult<SmallBitSet> {
        SmallBitSet::fromElements(events.iter().filter_map(|e| self.index(e)))
    }

    pub fn eventSetsForPDHaplotypes(
        &mut self,
        determinedEvents: &[Event],
        locusEvents: &[Event],
    ) -> HtsResult<EventSets<'a>> {
        let locus = self.overlapSet(locusEvents)?;
        let determined = self.overlapSet(determinedEvents)?;
        if self.size() == 1 {
            let single = if !locus.isEmpty() && determinedEvents.is_empty() {
                Vec::new()
            } else {
                vec![self.eventsInOrder[0]]
            };
            return Ok(Rc::from([single]));
        }
        let external = locus.isEmpty() && determined.isEmpty();
        if external {
            if let Some(cache) = &self.cachedEventSets {
                return Ok(Rc::clone(cache));
            }
        }
        let mut maximal: Vec<SmallBitSet> = Vec::new();
        let mut subset = SmallBitSet::fullSet(self.size())?;
        while !subset.isEmpty() {
            let i = subset.index() as usize;
            if self.allowedSubsets[i / 64] & (1u64 << (i % 64)) != 0
                && subset.intersection(&locus) == determined
                && !maximal.iter().any(|set| set.contains(&subset))
            {
                maximal.push(subset.copy());
            }
            subset.decrement();
        }
        let mut result = Vec::with_capacity(maximal.len());
        for mask in maximal {
            let mut set = JavaSet::new();
            for i in mask.stream(self.size()) {
                set.add(self.eventsInOrder[i as usize]).map_err(internal)?;
            }
            result.push(set.iter().map_err(internal)?.copied().collect());
        }
        let result: EventSets<'a> = Rc::from(result);
        if external {
            self.cachedEventSets = Some(Rc::clone(&result));
        }
        Ok(result)
    }
    pub fn causesBranching(&self) -> bool {
        self.eventsInOrder.len() > 1
    }
    pub fn size(&self) -> i32 {
        self.eventsInOrder.len() as i32
    }
    pub fn toDisplayString(&self, startPos: i32) -> String {
        let details = self
            .eventsInOrder
            .iter()
            .map(|e| PD::getDRAGENDebugEventString(startPos, e))
            .collect::<Vec<_>>()
            .join("->");
        format!("EventGroup: {details}")
    }
}

pub const MAX_BRANCH_PD_HAPS: usize = 128;

/// Combine the already clustered event groups for one determined allele.
/// None requests the original fallback to assembly, not an empty branch list.
pub fn computeBranches<'a>(
    eventGroups: &mut [EventGroup<'a>],
    determinedEvents: &[Event],
    allEventsAtDeterminedLocus: &[Event],
) -> HtsResult<Option<Vec<Vec<&'a Event>>>> {
    let mut branches: Vec<JavaSet<&'a Event>> = vec![JavaSet::new()];
    for group in eventGroups {
        let sets = group.eventSetsForPDHaplotypes(determinedEvents, allEventsAtDeterminedLocus)?;
        let Some((first, others)) = sets.split_first() else {
            // The Java loop leaves existing branches untouched for no choices.
            continue;
        };
        // Each old branch yields one result per choice. No deduplication
        // occurs across branches. Avoid building a list that would be dropped.
        if sets.len() > MAX_BRANCH_PD_HAPS / branches.len() {
            return Ok(None);
        }
        let mut extra = Vec::with_capacity(branches.len() * others.len());
        for branch in &branches {
            for other in others {
                // Guava union iterates the first set, then only new elements
                // from the second. newHashSet(Collection) sizes by union size.
                let mut union = branch
                    .iter()
                    .map_err(internal)?
                    .copied()
                    .collect::<Vec<_>>();
                for &event in other {
                    if !branch.contains(event).map_err(internal)? {
                        union.push(event);
                    }
                }
                extra.push(JavaSet::fromCollection(union).map_err(internal)?);
            }
        }
        for branch in &mut branches {
            branch.addAll(first.iter().copied()).map_err(internal)?;
        }
        branches.append(&mut extra);
    }
    let mut result = Vec::with_capacity(branches.len());
    for branch in branches {
        result.push(branch.iter().map_err(internal)?.copied().collect());
    }
    Ok(Some(result))
}

/// Construct one partially determined haplotype for each branch. The caller
/// retains the surrounding assembly fallback and total haplotype cap.
pub fn createFromBranch(
    refHap: ReferenceHaplotype<'_>,
    determinedEvents: &[Event],
    determinedLocus: i32,
    branch: &mut [&Event],
    allEventsHere: &[Event],
) -> HtsResult<PD> {
    branch.sort_by(|a, b| haplotypeSnpFirst(a, b));
    createNewPDHaplotypeFromEvents(
        refHap,
        determinedEvents.to_vec(),
        determinedLocus,
        branch.iter().copied().cloned().collect(),
        allEventsHere,
    )
}
