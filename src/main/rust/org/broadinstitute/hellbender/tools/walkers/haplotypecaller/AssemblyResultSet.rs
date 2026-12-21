//! Ordered assembly results for ordinary haplotypes.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegion,
    assembly_result::{AssemblyResult, SharedHaplotype},
    haplotype::Haplotype,
    haplotype_event::{invalid, Event},
    haplotype_event_map::EventMap,
    long_homopolymer_haplotype_collapsing_engine::LongHomopolymerHaplotypeCollapsingEngine,
    instance_method::invoke,
    read_threading_graph::ReadThreadingGraph,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::JNIEnv;
use std::{
    cmp::Ordering,
    collections::{BTreeMap, HashMap, HashSet},
    rc::Rc,
};

fn state(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

// Haplotype.equals uses the three fields below. Its location, score and CIGAR
// can change without affecting membership. Iteration always uses insertion order.
#[derive(PartialEq, Eq, Hash)]
struct Key(Rc<Vec<u8>>, bool, i32);
impl Key {
    fn of(h: &Haplotype) -> Self {
        Self(h.sharedBases(), h.isReference(), h.getUniquenessValue())
    }
}

#[derive(Default)]
pub struct AssemblyResultSet {
    assemblyResultByKmerSize: BTreeMap<i32, Rc<AssemblyResult>>,
    haplotypes: Vec<SharedHaplotype>,
    members: HashSet<Key>,
    originalAssemblyHaps: Vec<SharedHaplotype>,
    assemblyResultByHaplotype: HashMap<Key, Rc<AssemblyResult>>,
    regionForGenotyping: Option<Rc<AssemblyRegion>>,
    haplotypeCollapsingEngine: Option<LongHomopolymerHaplotypeCollapsingEngine>,
    fullReferenceWithPadding: Option<Rc<[u8]>>,
    paddedReferenceLoc: Option<Rc<SimpleInterval>>,
    variationPresent: bool,
    refHaplotype: Option<SharedHaplotype>,
    variationEvents: Option<Rc<Vec<Rc<Event>>>>,
    lastMaxMnpDistanceUsed: Option<i32>,
    debug: bool,
    isPartiallyDeterminedList: bool,
}
impl AssemblyResultSet {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn trimTo(
        &self,
        env: &mut JNIEnv,
        trimmedAssemblyRegion: Rc<AssemblyRegion>,
    ) -> HtsResult<Self> {
        let originals =
            self.calculateOriginalByTrimmedHaplotypes(env, trimmedAssemblyRegion.getPaddedSpan())?;
        if self.refHaplotype.is_none() {
            return Err(state("refHaplotype is null"));
        }
        let mut result = Self::new();
        for (trimmed, original) in originals {
            let h = Rc::new(std::cell::RefCell::new(trimmed));
            if let Some(ar) = self
                .assemblyResultByHaplotype
                .get(&Key::of(&original.borrow()))
            {
                result.addWithResult(h, ar.clone())?;
            } else {
                result.add(h)?;
            }
        }
        result.setRegionForGenotyping(trimmedAssemblyRegion);
        result.fullReferenceWithPadding = self.fullReferenceWithPadding.clone();
        result.paddedReferenceLoc = self.paddedReferenceLoc.clone();
        // The flag uses the untrimmed set, even when trimming removed an alternate.
        result.variationPresent = self.haplotypes.iter().any(|h| !h.borrow().isReference());
        if result.refHaplotype.is_none() {
            return Err(state("missing reference haplotype in the trimmed set"));
        }
        Ok(result)
    }
    fn calculateOriginalByTrimmedHaplotypes(
        &self,
        env: &mut JNIEnv,
        span: &SimpleInterval,
    ) -> HtsResult<Vec<(Haplotype, SharedHaplotype)>> {
        let mut trimmed = self.trimDownHaplotypes(env, span)?;
        // Keep each original attached to its key during the stable sort instead of
        // reconstructing a second ordered map after looking up each original.
        trimmed.sort_by(|(a, _), (b, _)| a.SIZE_AND_BASE_ORDER(b));
        Ok(trimmed)
    }
    fn trimDownHaplotypes(
        &self,
        env: &mut JNIEnv,
        span: &SimpleInterval,
    ) -> HtsResult<Vec<(Haplotype, SharedHaplotype)>> {
        use std::collections::hash_map::Entry;
        let mut by_trimmed = HashMap::new();
        for original in &self.haplotypes {
            let h = original.borrow();
            if let Some(trimmed) = h.trim(env, span, true)? {
                match by_trimmed.entry(Key::of(&trimmed)) {
                    Entry::Vacant(slot) => {
                        slot.insert((trimmed, original.clone()));
                    }
                    Entry::Occupied(mut slot) if h.isReference() => {
                        slot.insert((trimmed, original.clone()));
                    }
                    Entry::Occupied(_) => {}
                }
            } else if h.isReference() {
                return Err(state("trimming eliminates the reference haplotype"));
            }
        }
        let mut pairs = Vec::with_capacity(by_trimmed.len());
        for (mut trimmed, original) in by_trimmed.into_values() {
            if original.borrow().isReference() {
                // Rebuilding the reference resets its k-mer size, just as in GATK.
                let mut fixed = Haplotype::new(env, trimmed.getBases(), true)?;
                fixed.setCigar(trimmed.getCigar().expect("trim assigns a cigar"))?;
                fixed.setGenomeLocation(span.clone());
                fixed.setScore(trimmed.getScore());
                fixed.setAlignmentStartHapwrtRef(trimmed.getAlignmentStartHapwrtRef());
                trimmed = fixed;
            }
            pairs.push((trimmed, original));
        }
        Ok(pairs)
    }
    pub fn getReferenceHaplotype(&self) -> Option<&SharedHaplotype> {
        self.refHaplotype.as_ref()
    }
    pub fn isVariationPresent(&self) -> bool {
        self.variationPresent && self.haplotypes.len() > 1
    }
    pub fn debugDump(&self, env: &mut JNIEnv, owner: &str) -> HtsResult<()> {
        if self.haplotypes.is_empty() {
            return Ok(());
        }
        let region = self
            .getRegionForGenotyping()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let first = self.haplotypes[0].borrow();
        let coords = first
            .getGenomeLocation()
            .map_or_else(|| "null".into(), ToString::to_string);
        let mut lines = vec![
            format!("Active Region {}", region.getSpan()),
            format!("Extended Act Region {}", region.getPaddedSpan()),
            format!("Ref haplotype coords {coords}"),
            format!("Haplotype count {}", self.getHaplotypeCount()),
        ];
        let mut counts = BTreeMap::<i32, usize>::new();
        for ar in self.assemblyResultByHaplotype.values() {
            *counts.entry(ar.getKmerSize()?).or_default() += 1;
        }
        lines.push(format!("Kmer sizes count {}", counts.len()));
        lines.push(format!(
            "Kmer sizes values {:?}",
            counts.keys().collect::<Vec<_>>()
        ));
        for (size, n) in counts {
            lines.push(format!("Kmer size {size} count {n}"));
        }
        for line in lines {
            crate::logging_utils::log(env, owner, "debug", &line)?;
        }
        Ok(())
    }
    pub fn add(&mut self, h: SharedHaplotype) -> HtsResult<bool> {
        if h.borrow().getGenomeLocation().is_none() {
            return Err(invalid("haplotype genomeLocation cannot be null"));
        }
        if !self.members.insert(Key::of(&h.borrow())) {
            return Ok(false);
        }
        self.haplotypes.push(h.clone());
        self.updateReferenceHaplotype(&h)?;
        Ok(true)
    }
    pub fn addWithResult(&mut self, h: SharedHaplotype, ar: Rc<AssemblyResult>) -> HtsResult<bool> {
        if h.borrow().getGenomeLocation().is_none() {
            return Err(invalid(
                "the haplotype provided must have a genomic location",
            ));
        }
        let added = self.addAssemblyResult(&ar)?;
        let key = Key::of(&h.borrow());
        if self.members.contains(&key) {
            if let Some(prev) = self.assemblyResultByHaplotype.get(&key) {
                if !Rc::ptr_eq(prev, &ar) {
                    return Err(state(
                        "there is already a different assembly result for the input haplotype",
                    ));
                }
                return Ok(added);
            }
            self.assemblyResultByHaplotype.insert(key, ar);
            return Ok(true);
        }
        self.members.insert(Key::of(&h.borrow()));
        self.haplotypes.push(h.clone());
        self.assemblyResultByHaplotype.insert(key, ar);
        self.updateReferenceHaplotype(&h)?;
        if !h.borrow().isReference() {
            self.variationPresent = true;
        }
        Ok(true)
    }
    fn addAssemblyResult(&mut self, ar: &Rc<AssemblyResult>) -> HtsResult<bool> {
        use std::collections::btree_map::Entry;
        match self.assemblyResultByKmerSize.entry(ar.getKmerSize()?) {
            Entry::Vacant(slot) => {
                slot.insert(ar.clone());
                Ok(true)
            }
            Entry::Occupied(slot) if Rc::ptr_eq(slot.get(), ar) => Ok(false),
            _ => Err(state(
                "a different assembly result with the same kmerSize was already added",
            )),
        }
    }
    pub fn getRegionForGenotyping(&self) -> Option<&AssemblyRegion> {
        self.regionForGenotyping.as_deref()
    }
    /// Available while the trimmed genotyping region is still exclusively owned.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn getRegionForGenotypingMut(&mut self) -> HtsResult<&mut AssemblyRegion> {
        self.regionForGenotyping
            .as_mut()
            .and_then(Rc::get_mut)
            .ok_or_else(|| state("missing or shared genotyping region"))
    }
    pub fn sharedRegionForGenotyping(&self) -> Option<Rc<AssemblyRegion>> {
        self.regionForGenotyping.clone()
    }
    pub fn setRegionForGenotyping(&mut self, region: Rc<AssemblyRegion>) {
        self.regionForGenotyping = Some(region);
    }
    pub fn getHaplotypeCollapsingEngine(&self) -> Option<&LongHomopolymerHaplotypeCollapsingEngine> {
        self.haplotypeCollapsingEngine.as_ref()
    }

    pub fn setHaplotypeCollapsingEngine(
        &mut self,
        engine: Option<LongHomopolymerHaplotypeCollapsingEngine>,
    ) {
        self.haplotypeCollapsingEngine = engine;
    }

    pub fn getFullReferenceWithPadding(&self) -> Option<&[u8]> {
        self.fullReferenceWithPadding.as_deref()
    }
    pub fn setFullReferenceWithPadding(&mut self, reference: Rc<[u8]>) {
        self.fullReferenceWithPadding = Some(reference);
    }
    pub fn getPaddedReferenceLoc(&self) -> Option<&SimpleInterval> {
        self.paddedReferenceLoc.as_deref()
    }
    pub fn setPaddedReferenceLoc(&mut self, loc: SimpleInterval) {
        self.paddedReferenceLoc = Some(Rc::new(loc));
    }
    pub fn getHaplotypeCount(&self) -> usize {
        self.haplotypes.len()
    }
    pub fn getHaplotypeList(&self) -> &[SharedHaplotype] {
        &self.haplotypes
    }
    pub fn getMaximumKmerSize(&self) -> HtsResult<i32> {
        self.assemblyResultByKmerSize
            .keys()
            .next_back()
            .copied()
            .ok_or_else(|| state("there is yet no kmerSize in this assembly result set"))
    }
    pub fn hasMultipleKmerSizes(&self) -> bool {
        self.assemblyResultByKmerSize.len() > 1
    }
    pub fn getMinimumKmerSize(&self) -> HtsResult<i32> {
        self.assemblyResultByKmerSize
            .keys()
            .next()
            .copied()
            .ok_or_else(|| state("there is yet no kmerSize in this assembly result set"))
    }
    pub fn getUniqueReadThreadingGraph(&self, kmerSize: i32) -> Option<&ReadThreadingGraph> {
        self.assemblyResultByKmerSize
            .get(&kmerSize)?
            .getThreadingGraph()
    }
    fn updateReferenceHaplotype(&mut self, h: &SharedHaplotype) -> HtsResult<()> {
        if h.borrow().isReference() {
            if self.refHaplotype.is_some() {
                return Err(state(
                    "the assembly-result-set already have a reference haplotype that is different",
                ));
            }
            self.refHaplotype = Some(h.clone());
        }
        Ok(())
    }
    pub fn getVariationEvents(
        &mut self,
        env: &mut JNIEnv,
        maxMnpDistance: i32,
    ) -> HtsResult<Rc<Vec<Rc<Event>>>> {
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        let same = self.lastMaxMnpDistanceUsed.replace(maxMnpDistance) == Some(maxMnpDistance);
        if self.variationEvents.is_none()
            || !same
            || self.haplotypes.iter().any(|h| {
                let h = h.borrow();
                !h.isReference() && h.getEventMap().is_none()
            })
        {
            self.regenerateVariationEvents(env, maxMnpDistance)?;
        }
        Ok(self
            .variationEvents
            .as_ref()
            .expect("event map initialized")
            .clone())
    }
    pub fn regenerateVariationEvents(
        &mut self,
        env: &mut JNIEnv,
        maxMnpDistance: i32,
    ) -> HtsResult<()> {
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        if !self.haplotypes.is_empty() {
            let missing = || Failure(3, "java.lang.NullPointerException".into());
            EventMap::buildEventMapsForHaplotypes(
                env,
                self.haplotypes.iter().map(|h| h.borrow_mut()),
                self.getFullReferenceWithPadding().ok_or_else(missing)?,
                self.getPaddedReferenceLoc().ok_or_else(missing)?,
                self.debug,
                maxMnpDistance,
            )?;
        }
        self.variationEvents = Some(Rc::new(Self::getAllVariantContexts(env, &self.haplotypes)?));
        self.lastMaxMnpDistanceUsed = Some(maxMnpDistance);
        self.variationPresent = self.haplotypes.iter().any(|h| !h.borrow().isReference());
        Ok(())
    }
    /// The first two comparator keys are start and reference length. Only
    /// alleles tied on those keys need HTSJDK's alternate-allele comparison.
    fn getAllVariantContexts(
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
    ) -> HtsResult<Vec<Rc<Event>>> {
        let mut groups = BTreeMap::<(i32, i32), Vec<Rc<Event>>>::new();
        for h in haplotypes {
            let h = h.borrow();
            let map = h
                .getEventMap()
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            'event: for e in map.sharedEvents() {
                let tied = groups
                    .entry((e.getStart(), e.referenceLength()))
                    .or_default();
                let (mut left, mut right) = (0, tied.len());
                while left < right {
                    let mid = left + (right - left) / 2;
                    let cmp = invoke!(
                        env,
                        e.altAllele(),
                        "compareTo",
                        "(Ljava/lang/Object;)I",
                        &[tied[mid].altAllele().into()]
                    )?
                    .i()?;
                    match cmp.cmp(&0) {
                        Ordering::Equal => continue 'event,
                        Ordering::Less => right = mid,
                        Ordering::Greater => left = mid + 1,
                    }
                }
                tied.insert(left, e.clone());
            }
        }
        Ok(groups.into_values().flatten().collect())
    }
    pub fn setDebug(&mut self, debug: bool) {
        self.debug = debug;
    }
    // Clearing the active set in GATK preserves k-mer associations and the
    // previous event cache. Cache invalidation happens in getVariationEvents.
    pub fn clearHaplotypes(&mut self) {
        self.haplotypes.clear();
        self.members.clear();
        self.refHaplotype = None;
    }
    pub fn replaceAllHaplotypes(&mut self, list: &[SharedHaplotype]) -> HtsResult<()> {
        self.clearHaplotypes();
        for h in list {
            self.add(h.clone())?;
            if !h.borrow().isReference() {
                self.variationPresent = true;
            }
        }
        Ok(())
    }
    pub fn setPartiallyDeterminedMode(&mut self, mode: bool) {
        self.isPartiallyDeterminedList = mode;
    }
    pub fn isPartiallyDeterminedList(&self) -> bool {
        self.isPartiallyDeterminedList
    }
    pub fn storeAssemblyHaplotypes(&mut self) {
        self.originalAssemblyHaps.clone_from(&self.haplotypes);
    }
    pub fn hasOverwrittenHaps(&self) -> bool {
        !self.originalAssemblyHaps.is_empty()
    }
}
