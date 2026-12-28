//! Ordering and quality checks for a set of existing alignments.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::countUnclippedReadBases,
    failure::{Failure, HtsResult},
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_contig_alignments_modifier::splitGappedAlignment,
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, CigarOperator, SAMRecord};
use std::cmp::Ordering;

const ALIGNMENT_MQ_THRESHOLD: i32 = 20;

pub use crate::sv_annotation_utils::getCanonicalChromosomes;
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;
use rupicard_jdk::java::{lang::object::{JavaEq, JavaHash}, util::hash_set::HashSet};

pub const ALIGNMENT_LOW_READ_UNIQUENESS_THRESHOLD: i32 = 10;
const SECONDARY_CONFIGURATION_MQ_FILTER_THRESHOLD: i32 = 0;
pub(crate) const DEFAULT_OPERATOR_HASHES: [i32; 9] = [0,1,2,3,4,5,6,7,8];

const ALIGNMENT_MQ_THRESHOLD_FOR_SPEED_BOOST: i32 = 10;
const COVERAGE_MQ_NORMALIZATION_CONST: f64 = 60.0;

pub struct GoodAndBadMappings<'a> {
    goodMappings: Vec<&'a AlignmentInterval>,
    badMappings: Vec<&'a AlignmentInterval>,
    goodMappingToNonCanonicalChromosome: Option<AlignmentInterval>,
}

impl<'a> GoodAndBadMappings<'a> {
    pub fn getGoodMappings(&self) -> &[&'a AlignmentInterval] { &self.goodMappings }
    pub fn getBadMappings(&self) -> &[&'a AlignmentInterval] { &self.badMappings }
    pub fn getMayBeNullGoodMappingToNonCanonicalChromosome(&self) -> Option<&AlignmentInterval> {
        self.goodMappingToNonCanonicalChromosome.as_ref()
    }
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
        GoodAndBadMappings { goodMappings, badMappings, goodMappingToNonCanonicalChromosome: None }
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

// Preserve Java HashSet(Collection) encounter order before Guava enumerates
// the power set. CigarOperator identity hashes can be supplied by a caller
// reproducing a specific JVM run, just as for hashCodeWithOperatorHashes.
struct ConfigurationKey<'a>(&'a AlignmentInterval, i32);

impl JavaHash for ConfigurationKey<'_> {
    fn java_hash(&self) -> i32 { self.1 }
}
impl JavaEq for ConfigurationKey<'_> {
    fn java_equals(&self, other: &Self) -> bool { self.0 == other.0 }
}

// After gap splitting the new intervals no longer borrow the input contig.
struct SplitMappings {
    good: Vec<AlignmentInterval>,
    bad: Vec<AlignmentInterval>,
    nonCanonical: Option<AlignmentInterval>,
}

impl AlignedContig {
    pub fn hasOnly2Alignments(&self) -> bool { self.alignmentIntervals.len() == 2 }

    pub fn getHeadAlignment(&self) -> HtsResult<&AlignmentInterval> {
        self.alignmentIntervals.first().ok_or_else(|| Failure(3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into()))
    }

    pub fn getTailAlignment(&self) -> HtsResult<&AlignmentInterval> {
        self.alignmentIntervals.last().ok_or_else(|| Failure(3,
            "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".into()))
    }

    pub fn toString(&self) -> String {
        let mappings = self.alignmentIntervals.iter().map(AlignmentInterval::toPackedString)
            .collect::<Vec<_>>().join(", ");
        format!("({}, [{mappings}])", self.contigName)
    }

    pub fn pickBestConfigurations(
        &mut self,
        canonicalChromosomes: &LinkedHashSet<&str>,
        scoreDiffTolerance: f64,
    ) -> HtsResult<Vec<GoodAndBadMappings<'_>>> {
        self.pickBestConfigurationsWithOperatorHashes(canonicalChromosomes, scoreDiffTolerance, &DEFAULT_OPERATOR_HASHES)
    }

    pub fn pickBestConfigurationsWithOperatorHashes(
        &mut self,
        canonicalChromosomes: &LinkedHashSet<&str>,
        scoreDiffTolerance: f64,
        hashes: &[i32; 9],
    ) -> HtsResult<Vec<GoodAndBadMappings<'_>>> {
        if self.alignmentIntervals.len() == 1 {
            return Ok(vec![GoodAndBadMappings {
                goodMappings: vec![&self.alignmentIntervals[0]], badMappings: vec![],
                goodMappingToNonCanonicalChromosome: None,
            }]);
        }
        let maxCanonicalChrAlignerScore = self.alignmentIntervals.iter()
            .filter(|ai| canonicalChromosomes.contains(ai.referenceSpan.getContig()))
            .map(|ai| ai.alnScore).max().unwrap_or(0);
        // Up to ten hits, the original 'goods' list aliases alignmentIntervals.
        // Removing the special noncanonical hit then changes the source too.
        if self.alignmentIntervals.len() <= 10 {
            let all = self.alignmentIntervals.iter().collect::<Vec<_>>();
            let other = Self::getBetterNonCanonicalMapping(
                canonicalChromosomes, &all, maxCanonicalChrAlignerScore,
            ).cloned();
            if let Some(ref hit) = other {
                if let Some(i) = self.alignmentIntervals.iter().position(|a| a == hit) {
                    self.alignmentIntervals.remove(i);
                }
            }
            return Self::generateScoreAndPickConfigurations(
                self.alignmentIntervals.iter().collect(), vec![], other,
                canonicalChromosomes, maxCanonicalChrAlignerScore, scoreDiffTolerance, hashes,
            );
        }
        let mut filtered = self.heuristicSpeedUpWhenFacingManyMappings(
            canonicalChromosomes, maxCanonicalChrAlignerScore,
        );
        let newMax = filtered.goodMappings.iter()
            .filter(|ai| canonicalChromosomes.contains(ai.referenceSpan.getContig()))
            .map(|ai| ai.alnScore).max().unwrap_or(0);
        let other = Self::getBetterNonCanonicalMapping(
            canonicalChromosomes, &filtered.goodMappings, newMax,
        ).cloned();
        if let Some(ref hit) = other {
            if let Some(i) = filtered.goodMappings.iter().position(|a| *a == hit) {
                filtered.goodMappings.remove(i);
            }
        }
        Self::generateScoreAndPickConfigurations(
            filtered.goodMappings, filtered.badMappings, other,
            canonicalChromosomes, newMax, scoreDiffTolerance, hashes,
        )
    }

    fn generateScoreAndPickConfigurations<'a>(
        good: Vec<&'a AlignmentInterval>, bad: Vec<&'a AlignmentInterval>,
        other: Option<AlignmentInterval>, canonical: &LinkedHashSet<&str>,
        maxCanonicalScore: i32, tolerance: f64, hashes: &[i32;9],
    ) -> HtsResult<Vec<GoodAndBadMappings<'a>>> {
        let unsupported = |_| Failure(69, "Unsupported JDK HashSet tree bin in alignment configurations".into());
        let set = HashSet::fromCollection(good.iter().map(|&a|
            ConfigurationKey(a, a.hashCodeWithOperatorHashes(hashes))
        )).map_err(unsupported)?;
        let mut order: Vec<_> = set.iter().map_err(unsupported)?
            .enumerate().map(|(bit,k)| (bit,k.0)).collect();
        if order.len() > 30 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: Too many elements to create power set: {} > 30",
                order.len()
            )));
        }
        // Stable sorting before masking yields the same order as a stable
        // sort within each configuration. Keep just potential winners as the
        // running maximum increases; losers cannot qualify again.
        order.sort_by(|a,b| Self::getAlignmentIntervalComparator(a.1,b.1));
        let mut maxScore = f64::NEG_INFINITY;
        let mut winners: Vec<(f64, Vec<&AlignmentInterval>)> = Vec::new();
        let mut selected = Vec::with_capacity(order.len());
        let qualifies = |s:f64, max:f64| {
            s >= max || (!tolerance.is_nan() && max - s <= ulp(s).max(tolerance))
        };
        for mask in 0..(1u32 << order.len()) {
            selected.clear();
            for &(bit, hit) in &order {
                if mask & (1u32 << bit) != 0 { selected.push(hit); }
            }
            let score = Self::computeScoreOfConfiguration(&selected, canonical, maxCanonicalScore);
            if score > maxScore {
                maxScore = score;
                winners.retain(|(s,_)| qualifies(*s, maxScore));
            }
            if qualifies(score, maxScore) {
                winners.push((score,selected.clone()));
            }
        }
        Ok(winners.into_iter().map(|(_,picked)| {
            let mut left: Vec<_> = good.iter().copied().filter(|a| !picked.contains(a)).collect();
            left.extend_from_slice(&bad);
            GoodAndBadMappings { goodMappings: picked, badMappings: left, goodMappingToNonCanonicalChromosome: other.clone() }
        }).collect())
    }

    pub fn pickAndFilterConfigurations(
        &mut self, canonical: &LinkedHashSet<&str>, tolerance:f64,
    ) -> HtsResult<Vec<GoodAndBadMappings<'_>>> {
        let configs = self.pickBestConfigurations(canonical,tolerance)?;
        Ok(Self::filterSecondaryConfigurationsByMappingQualityThreshold(
            configs, SECONDARY_CONFIGURATION_MQ_FILTER_THRESHOLD,
        ))
    }

    fn filterSecondaryConfigurationsByMappingQualityThreshold(
        mut configs: Vec<GoodAndBadMappings<'_>>, threshold: i32,
    ) -> Vec<GoodAndBadMappings<'_>> {
        if configs.len() > 1 {
            let mut picked = None;
            for (i, config) in configs.iter().enumerate() {
                if !config.goodMappings.is_empty() && config.goodMappings.iter().all(|a| a.mapQual > threshold) {
                    if picked.is_some() { return configs; }
                    picked = Some(i);
                }
            }
            if let Some(i) = picked { return vec![configs.swap_remove(i)]; }
        }
        configs
    }

    fn splitGapsAndDropAlignmentContainedByOtherOnRead(config: GoodAndBadMappings<'_>) -> HtsResult<SplitMappings> {
        let mut good = Vec::with_capacity(config.goodMappings.len());
        let mut bad = config.badMappings.into_iter().cloned().collect::<Vec<_>>();
        for hit in config.goodMappings {
            if hit.containsGapOfEqualOrLargerSize(Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY) {
                good.extend(splitGappedAlignment(hit.clone(),Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY,
                    countUnclippedReadBases(&hit.cigarAlong5to3DirectionOfContig))?);
            } else { good.push(hit.clone()); }
        }
        // Keep repeated entries in 'bad': the insertion mapping list exposes
        // every containment decision in pair traversal order.
        for (i,one) in good.iter().enumerate() {
            for two in &good[i+1..] {
                if one.containsOnRead(two) { bad.push(two.clone()); }
                else if two.containsOnRead(one) { bad.push(one.clone()); }
            }
        }
        good.retain(|hit| !bad.contains(hit));
        good.sort_by(Self::getAlignmentIntervalComparator);
        Ok(SplitMappings{good,bad,nonCanonical:config.goodMappingToNonCanonicalChromosome})
    }

    fn getMaxOverlapPairs(config:&[AlignmentInterval]) -> Vec<(i32,i32)> {
        let mut result = vec![(-1,-1);config.len()];
        for (i,cur) in config.iter().enumerate() {
            let mut best = -1;
            let mut rear = i;
            for (j,other) in config.iter().enumerate().skip(i+1) {
                let bases = AlignmentInterval::overlapOnContig(cur,other);
                if bases <= best { break; }
                best = bases;
                rear = j;
            }
            if best > 0 {
                result[i].1 = best;
                result[rear].0 = result[rear].0.max(best);
            }
        }
        result
    }

    fn removeNonUniqueMappings(mut mappings:SplitMappings, mq:i32, unique:i32) -> SplitMappings {
        if mappings.good.len() <= 2 {return mappings;}
        let SplitMappings{good,bad,..}=&mut mappings;
        good.retain(|hit| {
            if hit.mapQual >= mq { true } else { bad.push(hit.clone()); false }
        });
        // Duplicate equal hits have already been removed by containment.
        // Compute all front/rear overlaps before removing the first hit.
        let mut overlaps=Self::getMaxOverlapPairs(good).into_iter();
        good.retain(|hit| {
            let (front,rear)=overlaps.next().expect("one pair per alignment");
            let span=hit.getSizeOnRead().wrapping_sub(front.max(0)).wrapping_sub(rear.max(0));
            if span >= unique { true } else { bad.push(hit.clone()); false }
        });
        mappings
    }

    pub fn reconstructContigFromBestConfiguration(
        &mut self, canonical: &LinkedHashSet<&str>, tolerance:f64,
    ) -> HtsResult<Vec<AssemblyContigWithFineTunedAlignments>> {
        self.reconstructContigWithOperatorHashes(canonical,tolerance,&DEFAULT_OPERATOR_HASHES)
    }

    pub fn reconstructContigWithOperatorHashes(
        &mut self, canonical: &LinkedHashSet<&str>, tolerance:f64, hashes:&[i32;9],
    ) -> HtsResult<Vec<AssemblyContigWithFineTunedAlignments>> {
        let picked=self.pickBestConfigurationsWithOperatorHashes(canonical,tolerance,hashes)?;
        let filtered=Self::filterSecondaryConfigurationsByMappingQualityThreshold(
            picked,SECONDARY_CONFIGURATION_MQ_FILTER_THRESHOLD);
        let ambiguous=filtered.len()>1;
        let mut retained=Vec::with_capacity(filtered.len());
        for candidate in filtered {
            // Both production branches call splitGaps(..., false).
            let split=Self::splitGapsAndDropAlignmentContainedByOtherOnRead(candidate)?;
            let result=Self::removeNonUniqueMappings(split,ALIGNMENT_MQ_THRESHOLD,ALIGNMENT_LOW_READ_UNIQUENESS_THRESHOLD);
            if result.good.len()!=2 || !Self::simpleChimeraWithStichableAlignments(&result.good[0],&result.good[1])? {
                retained.push(result);
            }
        }
        let mut out=Vec::with_capacity(retained.len());
        for result in retained {
            let source=Self::new(self.contigName.clone(),self.contigSequence.clone(),Some(result.good))?;
            out.push(AssemblyContigWithFineTunedAlignments::withMappings(
                source,result.bad.iter().map(AlignmentInterval::toPackedString).collect(),ambiguous,
                result.nonCanonical.as_ref()));
        }
        if ambiguous {
            out.sort_by_key(|tig| {
                let alignments=tig.getAlignments();
                (alignments.len(),alignments.iter().fold(0i32,|s,a|s.wrapping_add(a.mismatches)))
            });
        }
        Ok(out)
    }
}

// Math.ulp(double) equals the spacing for the exponent of abs(x), including
// the subnormal spacing for the lowest binade.
fn ulp(score:f64) -> f64 {
    let exponent=(score.to_bits()>>52)&0x7ff;
    match exponent {
        0=>f64::from_bits(1),
        1..=52=>f64::from_bits(1<<(exponent-1)),
        0x7ff=>score.abs(),
        _=>f64::from_bits((exponent-52)<<52),
    }
}
