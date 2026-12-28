//! HaplotypeCallerGenotypingEngine STR analysis and genotype prior selection.
//! Event pairs are borrowed from the haplotypes' EventMaps in traversal order.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams, dragstr_reference_analyzer::DragstrReferenceAnalyzer,
    failure::HtsResult, gatk_variant_context_utils_native::containsInlineIndelForAlleles,
    genotype_prior_calculator::GenotypePriorCalculator, qual_quantizer::log10,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::lang::math::min_f64;
use std::collections::BTreeSet;

fn isDragstrSTRAnalyzerNecessary<'a>(
    startPosKeySet: &BTreeSet<i32>,
    events: impl IntoIterator<Item = (&'a Allele, &'a Allele)>,
    dragstrParams: Option<&DragstrParams>,
    dontUseDragstrPriors: bool,
) -> bool {
    !startPosKeySet.is_empty()
        && dragstrParams.is_some()
        && !dontUseDragstrPriors
        && events.into_iter().any(|(reference, alternate)| {
            containsInlineIndelForAlleles(reference, std::slice::from_ref(alternate))
        })
}

/// Include the base immediately after the last event. Event starts are
/// absolute one-based coordinates, analyzer bounds are zero-based offsets.
pub fn constructDragstrReferenceSTRAnalyzerIfNecessary<'a, 'r>(
    events: impl IntoIterator<Item = (&'a Allele, &'a Allele)>,
    reference: &'r [u8],
    refLoc: &SimpleInterval,
    startPosKeySet: &BTreeSet<i32>,
    dragstrParams: Option<&DragstrParams>,
    dontUseDragstrPriors: bool,
) -> HtsResult<Option<DragstrReferenceAnalyzer<'r>>> {
    if !isDragstrSTRAnalyzerNecessary(startPosKeySet, events, dragstrParams, dontUseDragstrPriors) {
        return Ok(None);
    }
    let offset = startPosKeySet
        .first()
        .unwrap()
        .wrapping_sub(refLoc.getStart());
    let to = startPosKeySet
        .last()
        .unwrap()
        .wrapping_sub(refLoc.getStart())
        .wrapping_add(2);
    DragstrReferenceAnalyzer::of(
        reference,
        offset,
        to,
        dragstrParams.unwrap().maximumPeriod(),
    )
    .map(Some)
}

/// pos identifies the base following the event anchor in the original
/// padded reference, even if the emitted call is subsequently trimmed.
pub fn resolveGenotypePriorCalculator(
    strs: Option<&DragstrReferenceAnalyzer<'_>>,
    pos: i32,
    snpHeterozygosity: f64,
    indelHeterozygosity: f64,
    dragstrParams: Option<&DragstrParams>,
    dontUseDragstrPriors: bool,
    dragstrHetHomRatio: i32,
) -> HtsResult<GenotypePriorCalculator> {
    let Some(params) = dragstrParams.filter(|_| !dontUseDragstrPriors) else {
        return GenotypePriorCalculator::assumingHW(
            log10(snpHeterozygosity),
            log10(indelHeterozygosity),
        );
    };
    let ratio = f64::from(dragstrHetHomRatio);
    if let Some(strs) = strs {
        let period = strs.period(pos)?;
        let repeats = strs.repeatLength(pos)?;
        GenotypePriorCalculator::givenDragstrParams(
            params,
            period,
            repeats,
            log10(snpHeterozygosity),
            ratio,
        )
    } else {
        Ok(GenotypePriorCalculator::givenHetToHomRatio(
            log10(snpHeterozygosity),
            log10(indelHeterozygosity),
            log10(min_f64(snpHeterozygosity, indelHeterozygosity)),
            ratio,
        ))
    }
}

/// Use the read-likelihood allele ordering whenever the counts agree,
/// as in HC. Otherwise the validated merged VC supplies distinct alleles
/// in first-observed order for the model's allele permutation.
pub fn calculateGLsForThisEvent<M: crate::genotyping_model::GenotypingModel>(
    genotypingModel: &M,
    data: &crate::genotyping_data::GenotypingData<'_>,
    mergedVC: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    noCallAlleles: &std::sync::Arc<[Allele]>,
    paddedReference: &[u8],
    offsetForRefIntoEvent: i32,
    dragstrs: Option<&M::DragstrReferenceAnalyzer>,
) -> HtsResult<ruhtsjdk::htsjdk::variant::variantcontext::GenotypesContext> {
    use crate::{
        allele_list::AlleleList, failure::Failure, genotyping_data::sampleError,
        sample_list::SampleList,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::{
        GenotypeBuilder, GenotypesContext, GenotypesContextError,
    };
    fn failure(e: GenotypesContextError) -> Failure {
        Failure(
            3,
            match e.getMessage() {
                Some(msg) => format!("{}: {msg}", e.className()),
                None => e.className().into(),
            },
        )
    }
    let vcAlleles = mergedVC.getAlleles();
    let alleleList = if data.numberOfAlleles() as usize == vcAlleles.len() {
        data.asListOfAlleles()
    } else {
        vcAlleles
    };
    let likelihoods = genotypingModel.calculateLikelihoods(
        alleleList,
        data,
        paddedReference,
        offsetForRefIntoEvent,
        dragstrs,
    )?;
    let sampleCount = data.numberOfSamples();
    let mut result = GenotypesContext::withCapacity(sampleCount).map_err(failure)?;
    for s in 0..sampleCount {
        let units = data.getSample(s).map_err(sampleError)?;
        let name = String::from_utf16(units).map_err(|_| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: invalid UTF-16 sample name".into(),
            )
        })?;
        let mut builder = GenotypeBuilder::withName(name);
        builder.shared_alleles(noCallAlleles.clone());
        if let Some(pl) = likelihoods.sampleLikelihoods(s)?.getAsPLs().map_err(|e| {
            Failure(
                3,
                match e.getMessage() {
                    Some(msg) => format!("{}: {msg}", e.className()),
                    None => e.className().into(),
                },
            )
        })? {
            builder.PL(pl);
        }
        result.add(builder.into_genotype()).map_err(failure)?;
    }
    Ok(result)
}

use crate::failure::Failure;
use ruhtsjdk::htsjdk::variant::variantcontext::{
    VariantContext, VariantContextBuilder, VariantContextError,
};
use std::collections::HashMap;

fn variantError(error: VariantContextError) -> Failure {
    Failure(
        3,
        match error.getMessage() {
            Some(message) => format!("{}: {message}", error.className()),
            None => error.className().into(),
        },
    )
}

pub fn replaceWithSpanDelVC(
    variantContext: VariantContext,
    refAllele: &Allele,
    loc: i32,
) -> HtsResult<VariantContext> {
    if variantContext.getStart() == loc {
        return Ok(variantContext);
    }
    let mut builder = VariantContextBuilder::fromOwnedVariant(variantContext);
    builder
        .start(i64::from(loc))
        .stop(i64::from(loc))
        .alleles(vec![refAllele.clone(), Allele::SPAN_DEL])
        .noGenotypes();
    builder.makeOwned().map_err(variantError)
}

pub fn replaceSpanDels(
    eventsAtThisLoc: Vec<VariantContext>,
    refAllele: &Allele,
    loc: i32,
) -> HtsResult<Vec<VariantContext>> {
    eventsAtThisLoc
        .into_iter()
        .map(|vc| replaceWithSpanDelVC(vc, refAllele, loc))
        .collect()
}

struct AlleleScoredByHaplotypeScores<'a> {
    allele: &'a Allele,
    index: usize,
    bestHaplotypeScore: f64,
    secondBestHaplotypeScore: f64,
}
impl AlleleScoredByHaplotypeScores<'_> {
    fn compareTo(&self, other: &Self) -> i32 {
        if self.allele.isReference() != other.allele.isReference() {
            return if self.allele.isReference() { -1 } else { 1 };
        }
        if self.bestHaplotypeScore > other.bestHaplotypeScore {
            return -1;
        }
        if self.bestHaplotypeScore < other.bestHaplotypeScore {
            return 1;
        }
        // Only the second score uses Double.equals (signed zero and NaNs).
        let (a, b) = (
            self.secondBestHaplotypeScore,
            other.secondBestHaplotypeScore,
        );
        if a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan()) {
            return if a > b { -1 } else { 1 };
        }
        self.allele.compareTo(other.allele)
    }
}

/// The mapper contains distinct keys in the Java LinkedHashMap's order.
/// Read scores by reference so callers can retain the underlying haplotypes.
pub fn whichAllelesToKeepBasedonHapScores<H>(
    alleleMapper: &[(Allele, Vec<H>)],
    desiredNumOfAlleles: i32,
    getScore: impl Fn(&H) -> f64,
) -> Vec<Allele> {
    let count = desiredNumOfAlleles.max(0) as usize;
    if alleleMapper.len() <= count {
        return alleleMapper.iter().map(|(a, _)| a.clone()).collect();
    }
    let mut queue = Vec::with_capacity(alleleMapper.len());
    for (index, (allele, haplotypes)) in alleleMapper.iter().enumerate() {
        // Keep the two final elements of a stable ascending Double sort.
        let above = |a: f64, b: f64| a.is_nan() || (!b.is_nan() && a.total_cmp(&b).is_ge());
        let (mut first, mut second) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for h in haplotypes {
            let score = getScore(h);
            if above(score, first) {
                second = first;
                first = score;
            } else if above(score, second) {
                second = score;
            }
        }
        queue.push(AlleleScoredByHaplotypeScores {
            allele,
            index,
            bestHaplotypeScore: first,
            secondBestHaplotypeScore: second,
        });
        // Keep the Java PriorityQueue order, even when comparisons tie.
        let mut child = index;
        while child > 0 {
            let parent = (child - 1) / 2;
            if queue[child].compareTo(&queue[parent]) >= 0 {
                break;
            }
            queue.swap(child, parent);
            child = parent;
        }
    }
    let mut retained = vec![false; alleleMapper.len()];
    for _ in 0..count {
        retained[queue.swap_remove(0).index] = true;
        let mut parent = 0;
        while parent < queue.len() / 2 {
            let mut child = parent * 2 + 1;
            if child + 1 < queue.len() && queue[child].compareTo(&queue[child + 1]) > 0 {
                child += 1;
            }
            if queue[parent].compareTo(&queue[child]) <= 0 {
                break;
            }
            queue.swap(parent, child);
            parent = child;
        }
    }
    alleleMapper
        .iter()
        .zip(retained)
        .filter(|(_, keep)| *keep)
        .map(|((a, _), _)| a.clone())
        .collect()
}

/// Consumes the original record: Java mutates its list before building the
/// result. A Rust slice cannot contain null allele references.
pub fn removeExcessAltAllelesFromVC(
    inputVC: VariantContext,
    allelesToKeep: &[Allele],
) -> HtsResult<VariantContext> {
    let error = |s: &str| Failure(3, format!("java.lang.IllegalArgumentException: {s}"));
    if !allelesToKeep.iter().any(Allele::isReference) {
        return Err(error("alleles to keep doesn't contain reference allele!"));
    }
    let originalList = inputVC.getAlleles();
    if !allelesToKeep.iter().all(|a| originalList.contains(a)) {
        return Err(error("alleles to keep is not a subset of input VC alleles"));
    }
    if originalList.len() == allelesToKeep.len() {
        return Ok(inputVC);
    }
    let retained = originalList
        .iter()
        .filter(|a| allelesToKeep.contains(a))
        .cloned()
        .collect::<Vec<_>>();
    let mut builder = VariantContextBuilder::fromOwnedVariant(inputVC);
    builder.alleles(retained);
    builder.makeOwned().map_err(variantError)
}

pub fn removeAltAllelesIfTooManyGenotypes<H>(
    ploidy: i32,
    alleleMapper: &mut Vec<(Allele, Vec<H>)>,
    mergedVC: VariantContext,
    maxGenotypeCountToEnumerate: i32,
    practicalAlleleCountForPloidy: &mut HashMap<(i32, i32), i32>,
    getScore: impl Fn(&H) -> f64,
    mut warn: impl FnMut(&str),
) -> HtsResult<VariantContext> {
    use std::collections::hash_map::Entry;
    // A new maximum must not inherit a previous engine's cached budget.
    let key = (ploidy, maxGenotypeCountToEnumerate);
    let practical = match practicalAlleleCountForPloidy.entry(key) {
        Entry::Occupied(entry) => *entry.get(),
        Entry::Vacant(entry) => *entry.insert(
            crate::genotype_index_calculator::computeMaxAcceptableAlleleCount(
                ploidy,
                maxGenotypeCountToEnumerate,
            )
            .map_err(|e| Failure(3, e))?,
        ),
    };
    let original = alleleMapper.len() as i32;
    if original <= practical {
        return Ok(mergedVC);
    }
    let keep = whichAllelesToKeepBasedonHapScores(alleleMapper, practical, getScore);
    alleleMapper.retain(|(allele, _)| keep.contains(allele));
    let position = SimpleInterval::new(
        Some(mergedVC.getContig()),
        mergedVC.getStart(),
        mergedVC.getEnd(),
    )
    .map_err(|e| Failure(3, e.to_string()))?;
    let display = keep
        .iter()
        .map(Allele::toString)
        .collect::<Vec<_>>()
        .join(", ");
    warn(&format!("At position {position} removed alt alleles where ploidy is {ploidy} and original allele count is {original}, whereas after trimming the allele count becomes {practical}. Alleles kept are:[{display}]"));
    removeExcessAltAllelesFromVC(mergedVC, &keep)
}

/// The portion of assignGenotypeLikelihoods immediately before likelihood
/// marginalization. Supporting haplotypes remain borrowed in encounter order.
pub struct EventAtLocus<'a, H> {
    pub mergedVC: VariantContext,
    pub alleleMapper: Vec<(Allele, Vec<&'a H>)>,
    pub mergedAllelesListSizeBeforePossibleTrimming: usize,
}

pub fn prepareEvent<'a, H: crate::assembly_based_caller_utils_native::ActiveHaplotype>(
    haplotypes: &'a [H],
    loc: i32,
    referenceBase: u8,
    disableSpanningEventGenotyping: bool,
    ploidy: i32,
    maxGenotypeCountToEnumerate: i32,
    practicalAlleleCountForPloidy: &mut HashMap<(i32, i32), i32>,
    getScore: impl Fn(&H) -> f64,
    warn: impl FnMut(&str),
) -> HtsResult<Option<EventAtLocus<'a, H>>> {
    use crate::assembly_based_caller_utils_native::{
        createAlleleMapper, getVariantsFromActiveHaplotypes, makeMergedVariantContext,
    };
    let span = !disableSpanningEventGenotyping;
    let atLoc = getVariantsFromActiveHaplotypes(loc, haplotypes, span)?;
    let reference = Allele::createByte(referenceBase, true)
        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
    let replaced = replaceSpanDels(atLoc, &reference, loc)?;
    let Some(vc) = makeMergedVariantContext(&replaced)? else {
        return Ok(None);
    };
    let original = vc.getAlleles().len();
    let mut mapper = createAlleleMapper(&vc, loc, haplotypes, span)?;
    let merged = removeAltAllelesIfTooManyGenotypes(
        ploidy,
        &mut mapper,
        vc,
        maxGenotypeCountToEnumerate,
        practicalAlleleCountForPloidy,
        |h| getScore(*h),
        warn,
    )?;
    Ok(Some(EventAtLocus {
        mergedVC: merged,
        alleleMapper: mapper,
        mergedAllelesListSizeBeforePossibleTrimming: original,
    }))
}

#[cfg(not(feature = "htsjdk-jni"))]
use crate::allele_likelihoods_native::{
    AlleleIndexMap, MarginalizedReads, SampleEvidenceLikelihoods,
};
#[cfg(not(feature = "htsjdk-jni"))]
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[cfg(not(feature = "htsjdk-jni"))]
fn softUnclippedReadOverlapsInterval(
    read: &SAMRecord,
    contig: Option<&str>,
    target: &SimpleInterval,
) -> HtsResult<bool> {
    use rupicard_jdk::java::lang::j_str::JStr;
    let name=contig.ok_or_else(||crate::failure::Failure(3,"java.lang.NullPointerException: Cannot invoke \"String.equalsIgnoreCase(String)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getContig()\" is null".into()))?;
    if name != target.getContig()
        && !JStr::from(name)
            .equalsIgnoreCase(Some(&JStr::from(target.getContig())))
            .ok_or_else(|| {
                crate::failure::Failure(3, "Unsupported case folding in SAM reference name".into())
            })?
    {
        return Ok(false);
    }
    let start = crate::read_utils_native::getSoftStart(read)?;
    if start > target.getEnd() {
        return Ok(false);
    }
    let end = crate::read_utils_native::getSoftEnd(read)?;
    Ok(end >= target.getStart() && start <= end)
}

#[cfg(not(feature = "htsjdk-jni"))]
fn composeReadQualifiesForGenotypingPredicate(
    applyBQD: bool,
    applyFRD: bool,
) -> impl Fn(&SAMRecord, &SimpleInterval) -> HtsResult<bool> {
    move |read, target| {
        // SAMRecordToGATKReadAdapter also treats absent reference or
        // position as unmapped even if the SAM flag itself is clear.
        let contig = read
            .getContig()
            .filter(|name| *name != "*" && read.getAlignmentStart() != 0);
        if applyBQD || applyFRD {
            softUnclippedReadOverlapsInterval(read, contig, target)
        } else {
            // Preserve target.overlaps(read), including zero-reference CIGARs.
            Ok(contig == Some(target.getContig())
                && target.getStart() <= read.getEnd().map_err(crate::queryname_sam::sam_error)?
                && read.getStart() <= target.getEnd())
        }
    }
}

/// The caller keeps the expanded overlap as variantCallingSubsetUsed.
/// Each read slice is indexed by the corresponding sample's original IDs.
/// Project all samples before any changes to their shared filtered lists.
#[cfg(not(feature = "htsjdk-jni"))]
pub fn marginalizeForGenotyping<'a>(
    source: &'a mut [SampleEvidenceLikelihoods],
    map: &AlleleIndexMap,
    reads: &[&[SAMRecord]],
    variantCallingRelevantOverlap: &SimpleInterval,
    applyBQD: bool,
    applyFRD: bool,
    isNaturalLog: bool,
) -> HtsResult<Vec<MarginalizedReads<'a>>> {
    marginalizeForGenotypingFromReads(
        source, map, reads, variantCallingRelevantOverlap, applyBQD, applyFRD, isNaturalLog,
    )
}

#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) fn marginalizeForGenotypingFromReads<'a, R: std::borrow::Borrow<SAMRecord>>(
    source: &'a mut [SampleEvidenceLikelihoods],
    map: &AlleleIndexMap,
    reads: &[&[R]],
    variantCallingRelevantOverlap: &SimpleInterval,
    applyBQD: bool,
    applyFRD: bool,
    isNaturalLog: bool,
) -> HtsResult<Vec<MarginalizedReads<'a>>> {
    if source.len() != reads.len() {
        return Err(crate::failure::Failure(
            3,
            "Read and likelihood sample counts differ".into(),
        ));
    }
    let mut projected = source
        .iter_mut()
        .map(|s| s.marginalize(map, isNaturalLog))
        .collect::<HtsResult<Vec<_>>>()?;
    let qualifies = composeReadQualifiesForGenotypingPredicate(applyBQD, applyFRD);
    for (sample, group) in projected.iter_mut().zip(reads) {
        sample.retainEvidence(|id| {
            let read = group.get(id).ok_or_else(|| {
                crate::failure::Failure(3, "Missing read for sample likelihood".into())
            })?;
            qualifies(read.borrow(), variantCallingRelevantOverlap)
        })?;
    }
    Ok(projected)
}

/// Consume the genotyping projection at one called site. The input allele
/// list is the mapper's key order, with the optional <NON_REF> row added by
/// the caller. Reads and pre-genotyping exclusions use the same per-sample
/// indices as marginalizeForGenotyping, in the likelihoods' sample order.
#[cfg(not(feature = "htsjdk-jni"))]
pub fn prepareReadAlleleLikelihoodsForAnnotation<'a>(
    samples: Vec<MarginalizedReads<'a>>,
    alleles: Vec<Allele>,
    alleleMapper: &AlleleIndexMap,
    reads: &[&[SAMRecord]],
    perSampleFilteredReadList: &[&[usize]],
    callAlleles: &[Allele],
    relevantReadsOverlap: &SimpleInterval,
    emitReferenceConfidence: bool,
    useFilteredReadMapForAnnotations: bool,
    isSampleContaminationPresent: bool,
) -> HtsResult<(Vec<Allele>, Vec<MarginalizedReads<'a>>)> {
    prepareAnnotationFromReads(
        samples, alleles, alleleMapper, reads, perSampleFilteredReadList, callAlleles,
        relevantReadsOverlap, emitReferenceConfidence, useFilteredReadMapForAnnotations,
        isSampleContaminationPresent,
    )
}

#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) fn prepareAnnotationFromReads<'a, R: std::borrow::Borrow<SAMRecord>, I>(
    mut samples: Vec<MarginalizedReads<'a>>,
    mut alleles: Vec<Allele>,
    alleleMapper: &AlleleIndexMap,
    reads: &[&[R]],
    perSampleFilteredReadList: &[I],
    callAlleles: &[Allele],
    relevantReadsOverlap: &SimpleInterval,
    emitReferenceConfidence: bool,
    useFilteredReadMapForAnnotations: bool,
    isSampleContaminationPresent: bool,
) -> HtsResult<(Vec<Allele>, Vec<MarginalizedReads<'a>>)>
where
    I: Clone + IntoIterator,
    I::Item: std::borrow::Borrow<usize>,
{
    use crate::allele_likelihoods_native::{addNonReferenceAllele, updateNonRefAlleleLikelihoods};
    let mapped = alleleMapper.numberOfAlleles();
    let extraNonRef = emitReferenceConfidence
        && alleles.len() == mapped + 1
        && alleles.last() == Some(&Allele::NON_REF_ALLELE);
    if (alleles.len() != mapped && !extraNonRef)
        || samples.len() != reads.len()
        || samples.len() != perSampleFilteredReadList.len()
        || samples
            .iter()
            .any(|sample| sample.rows().len() != alleles.len())
    {
        return Err(crate::failure::Failure(
            3,
            "Inconsistent sample or allele dimensions".into(),
        ));
    }
    if !useFilteredReadMapForAnnotations && isSampleContaminationPresent {
        for sample in &mut samples {
            sample.remarginalize(alleleMapper)?;
        }
        // Projecting from the haplotypes drops any row added solely for
        // genotyping. A pre-existing <NON_REF> mapper key stays in place.
        alleles.truncate(mapped);
        let overlaps = composeReadQualifiesForGenotypingPredicate(false, false);
        for (sample, group) in samples.iter_mut().zip(reads) {
            sample.retainEvidence(|id| {
                let read = group.get(id).ok_or_else(|| {
                    crate::failure::Failure(3, "Missing read for sample likelihood".into())
                })?;
                overlaps(read.borrow(), relevantReadsOverlap)
            })?;
        }
        if emitReferenceConfidence {
            addNonReferenceAllele(&mut samples, &mut alleles, &Allele::NON_REF_ALLELE)?;
        }
    }
    if callAlleles.len() != alleles.len() {
        updateNonRefAlleleLikelihoods(&mut samples, &alleles, Some(callAlleles))?;
    }
    for (s, ids) in
        overlappingFilteredReads(reads, perSampleFilteredReadList, relevantReadsOverlap)?
    {
        samples[s].addEvidenceFromReads(reads[s], &ids, 0.0)?;
    }
    Ok((alleles, samples))
}

#[cfg(not(feature = "htsjdk-jni"))]
fn overlappingFilteredReads<R: std::borrow::Borrow<SAMRecord>, I>(
    reads: &[&[R]],
    perSampleFilteredReadList: &[I],
    loc: &SimpleInterval,
) -> HtsResult<Vec<(usize, Vec<usize>)>>
where
    I: Clone + IntoIterator,
    I::Item: std::borrow::Borrow<usize>,
{
    let mut selected = Vec::new();
    let overlaps = composeReadQualifiesForGenotypingPredicate(false, false);
    for (s, originalList) in perSampleFilteredReadList.iter().enumerate() {
        let mut newList = Vec::new();
        // Both a borrowed index slice and the HC exclusion range are
        // constant-size views. Materialize only the IDs that overlap.
        for item in (*originalList).clone() {
            let id = *std::borrow::Borrow::<usize>::borrow(&item);
            let read = reads[s].get(id).ok_or_else(|| {
                crate::failure::Failure(3, "Missing read for sample likelihood".into())
            })?;
            if overlaps(read.borrow(), loc)? {
                newList.push(id);
            }
        }
        if !newList.is_empty() {
            selected.push((s, newList));
        }
    }
    Ok(selected)
}

pub(crate) fn forceKeepAllele(
    allele: &ruhtsjdk::htsjdk::variant::variantcontext::Allele,
    referenceConfidenceMode: crate::reference_confidence_mode::ReferenceConfidenceMode,
) -> bool {
    use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
    allele == &Allele::NON_REF_ALLELE
        || referenceConfidenceMode
            != crate::reference_confidence_mode::ReferenceConfidenceMode::NONE
}

/// Only DRAGEN uses the STR analyzer for genotype likelihoods. Both
/// models use it when resolving genotype priors after the GL calculation.
pub trait HaplotypeCallerModel<'r>: crate::genotyping_model::GenotypingModel {
    fn likelihoodContext<'s>(
        strs: Option<&'s DragstrReferenceAnalyzer<'r>>,
    ) -> Option<&'s Self::DragstrReferenceAnalyzer>;
}

use crate::independent_sample_genotypes_model::IndependentSampleGenotypesModel;

impl<'r> HaplotypeCallerModel<'r> for IndependentSampleGenotypesModel {
    fn likelihoodContext<'s>(_strs: Option<&'s DragstrReferenceAnalyzer<'r>>) -> Option<&'s ()> {
        None
    }
}

impl<'r> HaplotypeCallerModel<'r> for crate::dragen_genotypes_model::DRAGENGenotypesModel<'r> {
    fn likelihoodContext<'s>(
        strs: Option<&'s DragstrReferenceAnalyzer<'r>>,
    ) -> Option<&'s DragstrReferenceAnalyzer<'r>> {
        strs
    }
}

/// The genotyping engine retains the upstream deletion state across loci.
/// A DRAGEN model borrows the evidence retained for the current event only.
pub struct HaplotypeCallerGenotypingEngine<'a, M = IndependentSampleGenotypesModel> {
    pub genotypingEngine: &'a mut crate::genotyping_engine_native::GenotypingEngine,
    pub alleleFrequencyCalculator:
        &'a crate::allele_frequency_calculator_native::AlleleFrequencyCalculator,
    pub genotypingModel: &'a M,
    pub maxAlternateAlleles: i32,
    pub annotateDiscovered: bool,
    pub genotypeAssignmentMethod: crate::genotype_assignment_method::GenotypeAssignmentMethod,
    pub usePosteriorProbabilitiesToCalculateQual: bool,
    pub referenceConfidenceMode: crate::reference_confidence_mode::ReferenceConfidenceMode,
    pub snpHeterozygosity: f64,
    pub indelHeterozygosity: f64,
    pub dragstrParams: Option<&'a DragstrParams>,
    pub dontUseDragstrPriors: bool,
    pub dragstrHetHomRatio: i32,
}

impl<M> HaplotypeCallerGenotypingEngine<'_, M> {
    /// The segment of assignGenotypeLikelihoods between read likelihood
    /// preparation (including optional NON_REF) and call annotation. Use the
    /// same engine in event order so spanning deletions retain their state.
    #[allow(clippy::too_many_arguments)]
    pub fn assignGenotypeLikelihoodsForEvent<'r>(
        &mut self,
        readAlleleLikelihoods: &crate::genotyping_data::GenotypingData<'_>,
        mergedVC: &VariantContext,
        noCallAlleles: &std::sync::Arc<[Allele]>,
        reference: &[u8],
        offsetForRefIntoEvent: i32,
        dragstrs: Option<&DragstrReferenceAnalyzer<'r>>,
        givenAlleles: &[crate::haplotype_event_native::Event],
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>>
    where
        M: HaplotypeCallerModel<'r>,
    {
        use crate::genotyping_engine_native::{GenotypingArguments, HaplotypeCallerSite};
        let genotypes = calculateGLsForThisEvent(
            self.genotypingModel,
            readAlleleLikelihoods,
            mergedVC,
            noCallAlleles,
            reference,
            offsetForRefIntoEvent,
            M::likelihoodContext(dragstrs),
        )?;
        let gpc = resolveGenotypePriorCalculator(
            dragstrs,
            offsetForRefIntoEvent.wrapping_add(1),
            self.snpHeterozygosity,
            self.indelHeterozygosity,
            self.dragstrParams,
            self.dontUseDragstrPriors,
            self.dragstrHetHomRatio,
        )?;
        let mut builder = VariantContextBuilder::fromVariant(mergedVC);
        builder.genotypes(genotypes);
        let input = builder.makeOwned().map_err(variantError)?;
        let args = GenotypingArguments {
            maxAlternateAlleles: self.maxAlternateAlleles,
            // The Java constructor passes false to GenotypingEngine even
            // when the later annotation engine has an AS group enabled.
            doAlleleSpecificCalcs: false,
            annotateDiscovered: self.annotateDiscovered,
        };
        let site = HaplotypeCallerSite {
            givenAlleles,
            referenceConfidenceMode: self.referenceConfidenceMode,
            genotypeAssignmentMethod: self.genotypeAssignmentMethod,
            genotypePriors: Some(&gpc),
            usePosteriorProbabilitiesToCalculateQual: self.usePosteriorProbabilitiesToCalculateQual,
        };
        self.genotypingEngine.calculateGenotypesForHaplotypeCaller(
            &input,
            self.alleleFrequencyCalculator,
            &args,
            &site,
            warn,
        )
    }
}

/// Invoke the selected annotations before propagating collapsed alleles or
/// reverse trimming. The callback can capture the feature context and both
/// likelihood matrices, which must remain keyed to the original alleles.
pub fn makeAnnotatedCall(
    reference: &[u8],
    refLoc: &SimpleInterval,
    sequenceDictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    mergedVC: &VariantContext,
    mergedAllelesListSizeBeforePossibleTrimming: usize,
    call: VariantContext,
    annotateContext: impl FnOnce(
        VariantContext,
        &crate::reference_context_memory::ReferenceContext<'_>,
    ) -> HtsResult<VariantContext>,
) -> HtsResult<VariantContext> {
    use crate::{
        assembly_based_caller_utils_native::EXT_COLLAPSED_TAG,
        reference_context_memory::ReferenceContext,
        reference_memory_source_native::ReferenceMemorySource,
        utils_reference_bases_native::ReferenceBases,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;
    let locus = SimpleInterval::new(
        Some(mergedVC.getContig()),
        mergedVC.getStart(),
        mergedVC.getEnd(),
    )
    .map_err(|e| Failure(3, e.to_string()))?;
    let refData =
        ReferenceMemorySource::new(ReferenceBases::new(reference, refLoc)?, sequenceDictionary);
    let referenceContext = ReferenceContext::new(refData, locus, refLoc)?;
    let mut untrimmedResult = annotateContext(call, &referenceContext)?;
    if let Some(value) = mergedVC
        .getAttribute(EXT_COLLAPSED_TAG)
        .filter(|v| !matches!(v, VariantAttribute::Null))
    {
        // CommonInfo.putAttribute(key, value) rejects overwrites, whereas
        // VariantContextBuilder.attribute replaces an existing value.
        if untrimmedResult.hasAttribute(EXT_COLLAPSED_TAG) {
            return Err(Failure(3,format!("java.lang.IllegalStateException: Attempting to overwrite key->value binding: key = {EXT_COLLAPSED_TAG} this = {}",untrimmedResult.getCommonInfo())));
        }
        let mut builder = VariantContextBuilder::fromOwnedVariant(untrimmedResult);
        builder.attribute(EXT_COLLAPSED_TAG, value.clone());
        untrimmedResult = builder.makeOwned().map_err(variantError)?;
    }
    if untrimmedResult.getAlleles().len() == mergedAllelesListSizeBeforePossibleTrimming {
        Ok(untrimmedResult)
    } else {
        crate::gatk_variant_context_utils_native::reverseTrimAlleles(untrimmedResult)
    }
}

/// Complete the post-genotyping part of assignGenotypeLikelihoods for
/// standard read-based annotations. The returned calls are VCF-bound.
/// Fragment, pedigree, overlap, and BAM-out annotations are separate paths.
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "annotations.rs"]
pub mod annotations;
