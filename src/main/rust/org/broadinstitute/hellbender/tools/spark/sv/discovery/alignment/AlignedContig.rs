//! Ordering and quality checks for a set of existing alignments.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_contig_alignments_modifier::splitGappedAlignment,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, CigarOperator, SAMRecord};
use std::cmp::Ordering;

const ALIGNMENT_MQ_THRESHOLD: i32 = 20;

pub use crate::sv_annotation_utils::getCanonicalChromosomes;
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;

const ALIGNMENT_MQ_THRESHOLD_FOR_SPEED_BOOST: i32 = 10;
const COVERAGE_MQ_NORMALIZATION_CONST: f64 = 60.0;

pub struct GoodAndBadMappings<'a> {
    goodMappings: Vec<&'a AlignmentInterval>,
    badMappings: Vec<&'a AlignmentInterval>,
}

impl<'a> GoodAndBadMappings<'a> {
    pub fn getGoodMappings(&self) -> &[&'a AlignmentInterval] { &self.goodMappings }
    pub fn getBadMappings(&self) -> &[&'a AlignmentInterval] { &self.badMappings }
}

impl AlignedContig {
    pub fn parseReadsAndOptionallySplitGappedAlignments(
        noSecondaryAlignments: &[&SAMRecord], gapSplitSensitivity: i32, splitGapped: bool,
    ) -> HtsResult<Self> {
        let first = noSecondaryAlignments.first().ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: input collection of GATK reads is empty".into())
        })?;
        let primaryAlignment = noSecondaryAlignments.iter().copied()
            .find(|r| !r.getSupplementaryAlignmentFlag())
            .ok_or_else(|| Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: no primary alignment for read {}",
                first.getReadName().unwrap_or("null")
            )))?;
        let cigar = primaryAlignment.getCigar().map_err(|e| Failure(3, e.to_string()))?;
        if cigar.containsOperator(CigarOperator::H) {
            return Err(Failure(3, format!(
                "java.lang.IllegalStateException: assumption that primary alignment does not contain hard clipping is invalid for read: {}",
                primaryAlignment.toString().map_err(|e| Failure(3, e.to_string()))?
            )));
        }
        let mut contigSequence = primaryAlignment.tryGetReadBases()
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?.to_vec();
        let mut parsedAlignments = Vec::new();
        if !primaryAlignment.getReadUnmappedFlag() {
            if primaryAlignment.getReadNegativeStrandFlag() {
                SequenceUtil::reverseComplementInPlace(&mut contigSequence);
            }
            parsedAlignments.reserve(noSecondaryAlignments.len());
            let unClippedContigLength = primaryAlignment.getReadLength();
            for read in noSecondaryAlignments {
                let interval = AlignmentInterval::fromSAMRecord(read)?;
                if splitGapped {
                    parsedAlignments.extend(splitGappedAlignment(interval, gapSplitSensitivity, unClippedContigLength)?);
                } else {
                    parsedAlignments.push(interval);
                }
            }
        }
        Self::new(primaryAlignment.getReadName().unwrap_or("null").into(),
                  contigSequence, Some(parsedAlignments))
    }

    pub fn heuristicSpeedUpWhenFacingManyMappings(
        &self,
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> GoodAndBadMappings<'_> {
        let (goodMappings, badMappings) = if self.alignmentIntervals.len() > 10 {
            self.alignmentIntervals.iter().partition(|a| {
                (!canonicalChromosomes.contains(a.referenceSpan.getContig())
                    && a.alnScore > maxCanonicalChrAlignerScore)
                    || a.mapQual > ALIGNMENT_MQ_THRESHOLD_FOR_SPEED_BOOST
            })
        } else {
            (self.alignmentIntervals.iter().collect(), Vec::new())
        };
        GoodAndBadMappings { goodMappings, badMappings }
    }

    pub fn getBetterNonCanonicalMapping<'a>(
        canonicalChromosomes: &LinkedHashSet<&str>,
        goodMappings: &[&'a AlignmentInterval],
        maxCanonicalChrAlignerScore: i32,
    ) -> Option<&'a AlignmentInterval> {
        let (canonical, other): (Vec<_>, Vec<_>) = goodMappings.iter().copied()
            .partition(|a| canonicalChromosomes.contains(a.referenceSpan.getContig()));
        if canonical.is_empty() || other.len() != 1 {
            return None;
        }
        if canonical.len() == 1 && !canonical[0].containsGapOfEqualOrLargerSize(
            Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY,
        ) {
            return None;
        }
        let canonicalScore = Self::computeScoreOfConfiguration(
            &canonical, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        let nonCanonicalScore = Self::computeScoreOfConfiguration(
            &other, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        // The Java comparison gives equal scores to the non-canonical hit.
        if canonicalScore > nonCanonicalScore { None } else { Some(other[0]) }
    }

    pub fn computeScoreOfConfiguration(
        configuration: &[&AlignmentInterval],
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> f64 {
        let explained = Self::computeTigExplainQualOfOneConfiguration(
            configuration, canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        let mut redundancy = 0i32;
        for (i, first) in configuration.iter().enumerate() {
            for second in &configuration[i + 1..] {
                redundancy = redundancy.wrapping_add(AlignmentInterval::overlapOnContig(first, second));
            }
        }
        explained - f64::from(redundancy)
    }

    fn computeTigExplainQualOfOneConfiguration(
        configuration: &[&AlignmentInterval],
        canonicalChromosomes: &LinkedHashSet<&str>,
        maxCanonicalChrAlignerScore: i32,
    ) -> f64 {
        let mut tigExplainedQual = 0.0;
        for alignment in configuration {
            let mut weight = f64::from(alignment.mapQual) / COVERAGE_MQ_NORMALIZATION_CONST;
            if !canonicalChromosomes.contains(alignment.referenceSpan.getContig()) {
                let bound = if alignment.alnScore > maxCanonicalChrAlignerScore { 1.0 } else { 0.0 };
                weight = weight.max(bound);
            }
            tigExplainedQual += weight * f64::from(alignment.getSizeOnRead());
        }
        tigExplainedQual
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct AlignedContig {
    contigName: String,
    contigSequence: Vec<u8>,
    alignmentIntervals: Vec<AlignmentInterval>,
}

impl AlignedContig {
    pub fn new(
        contigName: String,
        contigSequence: Vec<u8>,
        alignmentIntervals: Option<Vec<AlignmentInterval>>,
    ) -> HtsResult<Self> {
        let mut alignmentIntervals = alignmentIntervals.ok_or_else(|| Failure(3, format!(
            "java.lang.IllegalArgumentException: AlignedContig being constructed with null alignments: {contigName}"
        )))?;
        alignmentIntervals.sort_by(Self::getAlignmentIntervalComparator);
        Ok(Self { contigName, contigSequence, alignmentIntervals })
    }

    fn getAlignmentIntervalComparator(a: &AlignmentInterval, b: &AlignmentInterval) -> Ordering {
        a.startInAssembledContig.cmp(&b.startInAssembledContig)
            .then_with(|| a.referenceSpan.getContig().encode_utf16()
                .cmp(b.referenceSpan.getContig().encode_utf16()))
            .then_with(|| a.referenceSpan.getStart().cmp(&b.referenceSpan.getStart()))
    }

    pub fn getContigName(&self) -> &str { &self.contigName }
    pub fn getContigSequence(&self) -> &[u8] { &self.contigSequence }
    pub fn isUnmapped(&self) -> bool { self.alignmentIntervals.is_empty() }
    pub fn getAlignments(&self) -> &[AlignmentInterval] { &self.alignmentIntervals }

    pub fn equals(&self, other: Option<&Self>) -> bool {
        other == Some(self)
    }

    pub fn hashCode(&self) -> i32 {
        self.hashCodeWithOperatorHashes(&[0, 1, 2, 3, 4, 5, 6, 7, 8])
    }

    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        use rupicard_jdk::java::lang::j_str::JStr;
        let name = JStr::from(self.contigName.as_str()).hashCode();
        let bases = self.contigSequence.iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        });
        let intervals = self.alignmentIntervals.iter().fold(1i32, |h, interval| {
            h.wrapping_mul(31).wrapping_add(interval.hashCodeWithOperatorHashes(hashes))
        });
        name.wrapping_mul(31).wrapping_add(bases).wrapping_mul(31).wrapping_add(intervals)
    }

    pub(crate) fn serialize<W: std::io::Write>(
        &self, output: &mut crate::sv_read_metadata::KryoOutput<W>,
    ) -> std::io::Result<()> {
        use crate::sv_aligned_assembly::javaLength;
        output.writeString(Some(&self.contigName))?;
        output.writeInt(javaLength(self.contigSequence.len())?)?;
        output.writeBytes(&self.contigSequence)?;
        output.writeInt(javaLength(self.alignmentIntervals.len())?)?;
        for interval in &self.alignmentIntervals {
            interval.serialize(output)?;
        }
        Ok(())
    }

    pub(crate) fn deserialize(input: &mut impl std::io::Read) -> HtsResult<Self> {
        use crate::sv_aligned_assembly::{readCount, readInt, requiredString, underflow};
        use std::io::Read;
        let contigName = requiredString(input)?;
        let nBases = readInt(input)?;
        if nBases < 0 {
            return Err(Failure(3, format!("java.lang.NegativeArraySizeException: {nBases}")));
        }
        let mut contigSequence = Vec::with_capacity((nBases as usize).min(8192));
        input.take(nBases as u64).read_to_end(&mut contigSequence)
            .map_err(|err| Failure(3, err.to_string()))?;
        if contigSequence.len() != nBases as usize {
            return Err(underflow());
        }
        let nAlignments = readCount(input)?;
        let mut alignmentIntervals = Vec::with_capacity(nAlignments.min(128));
        for _ in 0..nAlignments {
            alignmentIntervals.push(AlignmentInterval::deserialize(input)?);
        }
        // The Kryo constructor preserves wire order, unlike the public constructor.
        Ok(Self { contigName, contigSequence, alignmentIntervals })
    }

    pub fn hasGoodMQ(&self) -> bool {
        if self.alignmentIntervals.len() < 2 {
            return self.alignmentIntervals.first().is_some_and(|a| a.mapQual > ALIGNMENT_MQ_THRESHOLD);
        }
        let mut notBadMappingsCount = 0;
        for alignment in &self.alignmentIntervals {
            if alignment.mapQual > ALIGNMENT_MQ_THRESHOLD {
                if alignment.containsGapOfEqualOrLargerSize(Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY) {
                    return true;
                }
                notBadMappingsCount += 1;
            }
        }
        notBadMappingsCount > 1
    }

    pub fn simpleChimeraWithStichableAlignments(
        intervalOne: &AlignmentInterval,
        intervalTwo: &AlignmentInterval,
    ) -> HtsResult<bool> {
        if intervalOne.startInAssembledContig > intervalTwo.startInAssembledContig {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Assumption that input intervals are sorted by their starts on read is violated.\tFirst: {}\tSecond: {}",
                intervalOne.toPackedString(), intervalTwo.toPackedString())));
        }
        if intervalOne.referenceSpan.getContig() != intervalTwo.referenceSpan.getContig()
            || intervalOne.forwardStrand != intervalTwo.forwardStrand
            || intervalOne.containsOnRead(intervalTwo) || intervalTwo.containsOnRead(intervalOne)
            || intervalOne.containsOnRef(intervalTwo) || intervalTwo.containsOnRef(intervalOne)
        {
            return Ok(false);
        }
        let overlapOnContig = AlignmentInterval::overlapOnContig(intervalOne, intervalTwo);
        let overlapOnRefSpan = AlignmentInterval::overlapOnRefSpan(intervalOne, intervalTwo)?;
        if overlapOnContig == 0 && overlapOnRefSpan == 0 {
            Ok(intervalTwo.referenceSpan.getStart().wrapping_sub(intervalOne.referenceSpan.getEnd()) == 1
                && intervalTwo.startInAssembledContig.wrapping_sub(intervalOne.endInAssembledContig) == 1)
        } else {
            Ok(overlapOnContig == overlapOnRefSpan)
        }
    }
}

use crate::{
    cigar_utils::countUnclippedReadBases,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments as TunedContig,
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet as OrderedSet,
};

pub const ALIGNMENT_LOW_READ_UNIQUENESS_THRESHOLD: i32 = 10;
const SECONDARY_CONFIGURATION_MQ_FILTER_THRESHOLD: i32 = 0;

/// Unlike the borrowed prefilter result, a selected configuration owns its
/// intervals so that splitting a gap may replace one interval with several.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Configuration {
    pub good: Vec<AlignmentInterval>,
    pub bad: Vec<AlignmentInterval>,
    pub nonCanonical: Option<AlignmentInterval>,
}

impl Configuration {
    pub fn getGoodMappings(&self) -> &[AlignmentInterval] { &self.good }
    pub fn getBadMappings(&self) -> &[AlignmentInterval] { &self.bad }
    pub fn getMayBeNullGoodMappingToNonCanonicalChromosome(&self) -> Option<&AlignmentInterval> {
        self.nonCanonical.as_ref()
    }

    pub fn hashCodeWithOperatorHashes(&self, hashes: &[i32; 9]) -> i32 {
        let step = |h: i32, v: i32| h.wrapping_mul(31).wrapping_add(v);
        let list = |items: &[AlignmentInterval]| items.iter().fold(1, |h, a| {
            step(h, a.hashCodeWithOperatorHashes(hashes))
        });
        step(step(list(&self.good), list(&self.bad)),
             self.nonCanonical.as_ref().map_or(0, |a| a.hashCodeWithOperatorHashes(hashes)))
    }
}

struct AlignmentKey<'a>(&'a AlignmentInterval);
impl JavaEq for AlignmentKey<'_> {
    fn java_equals(&self, other: &Self) -> bool { self.0 == other.0 }
}
impl JavaHash for AlignmentKey<'_> {
    fn java_hash(&self) -> i32 { self.0.hashCode() }
}

// Math.ulp uses the spacing above the magnitude, also for negative scores.
fn scoreWithinTolerance(score: f64, maximum: f64, tolerance: f64) -> bool {
    if score >= maximum { return true; }
    if tolerance.is_nan() { return false; }
    let magnitude = score.abs();
    let ulp = f64::from_bits(magnitude.to_bits() + 1) - magnitude;
    maximum - score <= ulp.max(tolerance)
}

impl AlignedContig {
    pub fn pickBestConfigurations(
        &self, canonical: &LinkedHashSet<&str>, tolerance: f64,
    ) -> HtsResult<Vec<Configuration>> {
        if let [single] = self.getAlignments() {
            return Ok(vec![Configuration { good: vec![single.clone()], ..Default::default() }]);
        }
        let canonicalScore = |alignment: &AlignmentInterval| {
            canonical.contains(alignment.referenceSpan.getContig()).then_some(alignment.alnScore)
        };
        let originalMax = self.getAlignments().iter().filter_map(canonicalScore).max().unwrap_or(0);
        let GoodAndBadMappings { mut goodMappings, badMappings } =
            self.heuristicSpeedUpWhenFacingManyMappings(canonical, originalMax);
        let remainingMax = goodMappings.iter().copied().filter_map(canonicalScore).max().unwrap_or(0);
        let alternate = Self::getBetterNonCanonicalMapping(canonical, &goodMappings, remainingMax);
        if let Some(other) = alternate {
            if let Some(index) = goodMappings.iter().position(|x| *x == other) {
                goodMappings.remove(index);
            }
        }
        Self::generateScoreAndPickConfigurations(
            &goodMappings, &badMappings, alternate, canonical, remainingMax, tolerance,
        )
    }

    fn generateScoreAndPickConfigurations(
        good: &[&AlignmentInterval], bad: &[&AlignmentInterval], alternate: Option<&AlignmentInterval>,
        canonical: &LinkedHashSet<&str>, maximumAS: i32, tolerance: f64,
    ) -> HtsResult<Vec<Configuration>> {
        let unsupported = |error| Failure(69, format!("Unsupported alignment set ordering: {error:?}"));
        let unique = OrderedSet::fromCollection(good.iter().copied().map(AlignmentKey))
            .map_err(unsupported)?;
        let mut ranked: Vec<_> = unique.iter().map_err(unsupported)?
            .enumerate().map(|(bit, key)| (bit, key.0)).collect();
        if ranked.len() > 30 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: Too many elements to create power set: {} > 30", ranked.len()
            )));
        }
        // Guava enumerates masks in increasing order. Sort the complete set
        // stably once, keeping the original bit for each distinct interval.
        ranked.sort_by(|a,b| Self::getAlignmentIntervalComparator(a.1,b.1));
        let ranked = ranked.as_slice();
        let select = |mask: u32| ranked.iter().filter_map(move |&(bit, item)| {
            (mask & (1u32 << bit) != 0).then_some(item)
        });
        let mut best = f64::NEG_INFINITY;
        let mut winners: Vec<(u32, f64)> = Vec::new();
        let mut configuration = Vec::with_capacity(ranked.len());
        for mask in 0..(1u32 << ranked.len()) {
            configuration.clear();
            configuration.extend(select(mask));
            let score = Self::computeScoreOfConfiguration(&configuration, canonical, maximumAS);
            if score > best {
                best = score;
                // The maximum never falls. A score outside its own tolerance
                // cannot be eligible at any later maximum.
                winners.retain(|&(_, s)| scoreWithinTolerance(s, best, tolerance));
            }
            if scoreWithinTolerance(score, best, tolerance) {
                winners.push((mask, score));
            }
        }
        Ok(winners.into_iter().map(|(mask, _)| {
            let picked: Vec<_> = select(mask).cloned().collect();
            let mut rejected: Vec<_> = good.iter().copied()
                .filter(|a| !picked.contains(a)).cloned().collect();
            rejected.extend(bad.iter().copied().cloned());
            Configuration { good: picked, bad: rejected, nonCanonical: alternate.cloned() }
        }).collect())
    }

    pub fn filterSecondaryConfigurationsByMappingQualityThreshold(
        mut configurations: Vec<Configuration>, threshold: i32,
    ) -> Vec<Configuration> {
        if configurations.len() <= 1 { return configurations; }
        let mut only = None;
        for (index, item) in configurations.iter().enumerate() {
            if !item.good.is_empty() && item.good.iter().all(|a| a.mapQual > threshold) {
                if only.is_some() { return configurations; }
                only = Some(index);
            }
        }
        if let Some(index) = only {
            vec![configurations.swap_remove(index)]
        } else {
            configurations
        }
    }

    pub fn pickAndFilterConfigurations(
        &self, canonical: &LinkedHashSet<&str>, tolerance: f64,
    ) -> HtsResult<Vec<Configuration>> {
        Ok(Self::filterSecondaryConfigurationsByMappingQualityThreshold(
            self.pickBestConfigurations(canonical, tolerance)?,
            SECONDARY_CONFIGURATION_MQ_FILTER_THRESHOLD,
        ))
    }

    fn splitOne(alignment: &AlignmentInterval) -> HtsResult<Vec<AlignmentInterval>> {
        let gap = Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY;
        if !alignment.containsGapOfEqualOrLargerSize(gap) {
            return Ok(vec![alignment.clone()]);
        }
        let length = countUnclippedReadBases(&alignment.cigarAlong5to3DirectionOfContig);
        splitGappedAlignment(alignment.clone(), gap, length)
    }

    pub fn gappedAlignmentOffersBetterCoverage(
        gapped: &AlignmentInterval, overlapping: &AlignmentInterval,
    ) -> bool {
        let diff = gapped.getSizeOnRead().wrapping_sub(overlapping.getSizeOnRead());
        diff > 0 || diff == 0 && gapped.alnScore > overlapping.alnScore
    }

    pub fn splitGapsAndKeepChildrenTogether(mut configuration: Configuration) -> HtsResult<Configuration> {
        let original = &configuration.good;
        let children = original.iter().map(Self::splitOne).collect::<HtsResult<Vec<_>>>()?;
        let mut keep = vec![true; original.len()];
        for (i, parent) in original.iter().enumerate() {
            if !keep[i] || children[i].len() == 1 { continue; }
            for (j, other) in original.iter().enumerate() {
                if i == j || AlignmentInterval::overlapOnContig(parent, other) == 0 { continue; }
                if children[i].iter().any(|child| other.containsOnRead(child)) {
                    let loser = if Self::gappedAlignmentOffersBetterCoverage(parent, other) { j } else { i };
                    keep[loser] = false;
                }
            }
        }
        configuration.good.clear();
        for (high, parts) in keep.into_iter().zip(children) {
            if high { configuration.good.extend(parts); } else { configuration.bad.extend(parts); }
        }
        configuration.good.sort_by(Self::getAlignmentIntervalComparator);
        Ok(configuration)
    }

    pub fn splitGapsAndDropAlignmentContainedByOtherOnRead(
        mut configuration: Configuration,
    ) -> HtsResult<Configuration> {
        let mut split = Vec::new();
        for parent in &configuration.good {
            split.extend(Self::splitOne(parent)?);
        }
        for (i, one) in split.iter().enumerate() {
            for two in &split[i+1..] {
                if one.containsOnRead(two) {
                    configuration.bad.push(two.clone());
                } else if two.containsOnRead(one) {
                    configuration.bad.push(one.clone());
                }
            }
        }
        // removeAll compares by value, including original rejected mappings.
        split.retain(|a| !configuration.bad.contains(a));
        split.sort_by(Self::getAlignmentIntervalComparator);
        configuration.good = split;
        Ok(configuration)
    }

    pub fn splitGaps(configuration: Configuration, together: bool) -> HtsResult<Configuration> {
        if together { Self::splitGapsAndKeepChildrenTogether(configuration) }
        else { Self::splitGapsAndDropAlignmentContainedByOtherOnRead(configuration) }
    }
}

impl AlignedContig {
    /// One pair per input position. Like the original map, equal intervals
    /// refer to the last value written for that key.
    pub fn getMaxOverlapPairs(items: &[AlignmentInterval]) -> Vec<(i32, i32)> {
        let mut overlaps = vec![(-1i32, -1i32); items.len()];
        for (i, first) in items.iter().enumerate() {
            let (mut index, mut maximum) = (i, -1);
            for (j, next) in items.iter().enumerate().skip(i+1) {
                let overlap = AlignmentInterval::overlapOnContig(first, next);
                if overlap <= maximum { break; }
                index = j;
                maximum = overlap;
            }
            if maximum > 0 {
                overlaps[i].1 = maximum;
                overlaps[index].0 = overlaps[index].0.max(maximum);
            }
        }
        for i in 0..items.len() {
            if let Some(last) = items.iter().rposition(|a| a == &items[i]) {
                overlaps[i] = overlaps[last];
            }
        }
        overlaps
    }

    pub fn removeNonUniqueMappings(mut config: Configuration, minimumMQ: i32, unique: i32) -> Configuration {
        if config.good.len() <= 2 { return config; }
        let Configuration { good, bad, .. } = &mut config;
        good.retain(|a| {
            if a.mapQual >= minimumMQ { return true; }
            bad.push(a.clone());
            false
        });
        // Measure all overlaps before dropping short spans. Recomputing after
        // each removal changes which of the adjacent candidates survive.
        let pairs = Self::getMaxOverlapPairs(good);
        let mut selected = Vec::new();
        for (a, (front, rear)) in good.drain(..).zip(pairs) {
            let span = a.getSizeOnRead().wrapping_sub(front.max(0)).wrapping_sub(rear.max(0));
            if span >= unique { selected.push(a); } else { bad.push(a); }
        }
        *good = selected;
        config
    }

    pub fn getConfigurationComparator(a: &TunedContig, b: &TunedContig) -> Ordering {
        let mismatches = |tig: &TunedContig| tig.getAlignments().iter()
            .fold(0i32, |m, x| m.wrapping_add(x.mismatches));
        a.getAlignments().len().cmp(&b.getAlignments().len())
            .then_with(|| mismatches(a).cmp(&mismatches(b)))
    }

    pub fn reconstructContigFromBestConfiguration(
        &self, canonical: &LinkedHashSet<&str>, tolerance: f64,
    ) -> HtsResult<Vec<TunedContig>> {
        let choices = self.pickAndFilterConfigurations(canonical, tolerance)?;
        let ambiguous = choices.len() > 1;
        let mut results = Vec::new();
        for config in choices {
            let selected = Self::removeNonUniqueMappings(
                Self::splitGaps(config, false)?, ALIGNMENT_MQ_THRESHOLD, ALIGNMENT_LOW_READ_UNIQUENESS_THRESHOLD,
            );
            if let [first, second] = selected.good.as_slice() {
                if Self::simpleChimeraWithStichableAlignments(first, second)? { continue; }
            }
            let tig = Self::new(self.contigName.clone(), self.contigSequence.clone(), Some(selected.good))?;
            let mappings = selected.bad.iter().map(AlignmentInterval::toPackedString).collect();
            results.push(TunedContig::withNonCanonicalAlignment(
                tig, mappings, ambiguous, selected.nonCanonical.as_ref(),
            ));
        }
        results.sort_by(Self::getConfigurationComparator);
        Ok(results)
    }
}

#[cfg(test)]
mod configuration_tests {
    use super::*;

    fn canonical() -> LinkedHashSet<&'static str> {
        let mut set = LinkedHashSet::withCapacity(16).unwrap();
        for name in ["chr2", "chr20", "chr21", "20"] { set.add(name); }
        set
    }

    fn intervals(tags: &[&str]) -> Vec<AlignmentInterval> {
        tags.iter().map(|tag| AlignmentInterval::fromSATag(tag).unwrap()).collect()
    }

    fn config(tags: &[&str]) -> Configuration {
        Configuration { good: intervals(tags), ..Default::default() }
    }

    #[test]
    fn canonical_chr2_keeps_the_equally_scored_alt_as_an_annotation() {
        let hits = intervals(&[
            "chr2,1422222,-,139M56I75M,60,56,142",
            "chr2_KI270774v1_alt,105288,-,127M1I27M1I114M,56,13,179",
        ]);
        let contig = AlignedContig::new("chr2-test".into(), vec![65; 270], Some(hits.clone())).unwrap();
        let best = contig.pickBestConfigurations(&canonical(), 0.0).unwrap();
        assert_eq!(best.len(), 1);
        assert_eq!(best[0].good, hits[..1]);
        assert_eq!(best[0].nonCanonical.as_ref(), Some(&hits[1]));
    }

    #[test]
    fn original_configuration_counts_include_the_one_ulp_tie() {
        // Geometry and expected counts from AssemblyContigAlignmentsRDDProcessorUnitTest.forMiscFunctions.
        // The scoring stage never reads the bases. Use synthetic sequences of the same lengths.
        let cases: &[(usize, &[&str], usize)] = &[
            (1148, &["chr21,1948156,+,257M4I182M2I342M361S,60,8,733",
                     "chr21,1948935,+,892H256M,60,3,241"], 1),
            (270, &["chr2,1422222,-,139M56I75M,60,56,142",
                    "chr2_KI270774v1_alt,105288,-,127M1I27M1I114M,56,13,179"], 3),
            (3364, &["chr21,30374719,+,966M1D36M2362H,60,6,960",
                     "chr21,30375922,+,825S33M1D1047M7D553M5D906M,60,24,2423",
                     "chr1_KI270760v1_alt,22529,+,966M1D36M2362H,14,3,975",
                     "chr1_KI270760v1_alt,23681,+,825H33M1D2506M,60,2,2517"], 2),
            (682, &["chr20,60230348,-,682M,57,68,342",
                    "chrUn_JTFH01001804v1_decoy,3674,+,627M55H,60,1,622"], 2),
        ];
        // TestUtilsForAssemblyBasedSVDiscovery.b38_canonicalChromosomes
        // comes from the two-chromosome reference, so neither chr2 hit is canonical.
        let mut b38 = LinkedHashSet::withCapacity(2).unwrap();
        b38.add("chr20");
        b38.add("chr21");
        for &(size, tags, expected) in cases {
            let contig = AlignedContig::new("test".into(), vec![b'A';size], Some(intervals(tags))).unwrap();
            let results = contig.pickBestConfigurations(&b38, 0.0).unwrap();
            assert_eq!(results.len(), expected, "size={size}");
            if expected == 1 {
                assert_eq!(contig.pickAndFilterConfigurations(&b38, 0.0).unwrap()[0].good.len(), 2);
            }
        }
        let n = 1.0_f64.to_bits();
        assert!(scoreWithinTolerance(1.0, f64::from_bits(n + 1), 0.0));
        assert!(!scoreWithinTolerance(1.0, f64::from_bits(n + 2), 0.0));
        assert!(scoreWithinTolerance(1.0, f64::from_bits(n + 2), 2.0 * f64::EPSILON));
    }

    #[test]
    fn overlaps_are_measured_on_both_sides_before_removal() {
        let items = intervals(&[
            "20,101,+,1447M1164S,60,0,1447", "20,201,+,1165H338M1108H,60,0,338",
            "20,301,+,1447S184M980S,60,0,184", "20,401,+,1553H1058M,60,0,1058",
        ]);
        assert_eq!(AlignedContig::getMaxOverlapPairs(&items),
                   [(-1,282), (282,56), (56,78), (78,-1)]);
        let input = config(&["20,1,+,10M29S,20,0,10", "20,51,+,10S9M20S,60,0,9",
                             "20,81,+,19S10M10S,19,0,10", "20,121,+,29S10M,60,0,10"]);
        let result = AlignedContig::removeNonUniqueMappings(input, 20, 10);
        assert_eq!(result.good.iter().map(|x| x.mapQual).collect::<Vec<_>>(), [20,60]);
        assert_eq!(result.bad.iter().map(|x| x.mapQual).collect::<Vec<_>>(), [19,60]);
    }

    #[test]
    fn gap_policies_separate_a_partially_covered_sibling_pair() {
        let input = config(&["20,1000001,+,950M50S,60,0,950", "20,1000101,+,100S300M200D600M,60,0,900"]);
        let together = AlignedContig::splitGaps(input.clone(), true).unwrap();
        assert_eq!((together.good.len(), together.bad.len()), (1,2));
        let independent = AlignedContig::splitGaps(input, false).unwrap();
        assert_eq!((independent.good.len(), independent.bad.len()), (2,1));
        assert_eq!(independent.good[1].getSizeOnRead(), 600);
    }

    #[test]
    fn secondary_ties_resolve_only_for_one_strictly_positive_minimum() {
        let strong = config(&["20,101,+,100M,60,0,100"]);
        let weak = config(&["20,301,+,100M,0,0,100"]);
        let filter = AlignedContig::filterSecondaryConfigurationsByMappingQualityThreshold;
        let tied = vec![weak.clone(), strong.clone(), strong.clone()];
        assert_eq!(filter(tied.clone(), 0), tied);
        assert_eq!(filter(vec![weak, Configuration::default(), strong.clone()], 0), [strong]);
    }

    #[test]
    fn duplicate_intervals_share_one_bit_and_large_sets_fail_before_enumeration() {
        let repeated = intervals(&["20,101,+,100M,60,0,100"]);
        let duplicates = AlignedContig::new("dup".into(), vec![b'A';100],
                                             Some(vec![repeated[0].clone();31])).unwrap();
        let result = duplicates.pickBestConfigurations(&canonical(), 0.0).unwrap();
        assert_eq!(result.len(), 1);
        assert_eq!(result[0].good, repeated);
        assert!(result[0].bad.is_empty());
        let many = (0..31).map(|i| {
            AlignmentInterval::fromSATag(&format!("20,{},+,100M,60,0,100", 1 + i * 200)).unwrap()
        }).collect();
        let contig = AlignedContig::new("many".into(), vec![b'A';100], Some(many)).unwrap();
        assert!(matches!(contig.pickBestConfigurations(&canonical(), 0.0),
                         Err(err) if err.0 == 3 && err.1.contains("31 > 30")));
    }
}
