//! Translate assembled events into a merged site's supporting haplotypes.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_event_map_native::EventMap,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use std::collections::HashSet;

#[path = "AssemblyBasedCallerUtils/pileup_haplotypes.rs"]
mod pileup_haplotypes;
pub use pileup_haplotypes::{filterPileupHaplotypes,getKmerReadCounts};

#[path = "AssemblyBasedCallerUtils/realign.rs"]
mod realign;
pub use realign::realignReadsToTheirBestHaplotype;
pub(crate) use realign::realignRecordsToTheirBestHaplotypeWithAligner;

#[path = "AssemblyBasedCallerUtils/split_reads.rs"]
mod split_reads;
pub use split_reads::splitReadsBySample;
pub(crate) use split_reads::splitRecordsBySample;

/// Borrow the region's event maps. A partially determined haplotype can
/// provide evidence at its determined position only.
pub trait ActiveHaplotype {
    fn getEventMap(&self) -> &EventMap;
    fn getDeterminedPosition(&self) -> Option<i64> {
        None
    }
}

pub fn getVariantsFromActiveHaplotypes<H: ActiveHaplotype>(
    loc: i32,
    haplotypes: &[H],
    includeSpanningEvents: bool,
) -> HtsResult<Vec<VariantContext>> {
    let mut events = HashSet::new();
    let mut result = Vec::new();
    for (hapNumber, haplotype) in haplotypes.iter().enumerate() {
        for event in haplotype.getEventMap().getOverlappingEvents(loc) {
            if (includeSpanningEvents || event.getStart() == loc) && events.insert(event) {
                result.push(event.convertToVariantContext(format!("HC{hapNumber}"))?);
            }
        }
    }
    Ok(result)
}

/// Ordered keys match the LinkedHashMap, including unsupported alternates.
/// Entries borrow the original haplotype objects and preserve row identity.
pub fn createAlleleMapper<'a, H: ActiveHaplotype>(
    mergedVC: &VariantContext,
    loc: i32,
    haplotypes: &'a [H],
    emitSpanningDels: bool,
) -> HtsResult<Vec<(Allele, Vec<&'a H>)>> {
    let reference = mergedVC.getReference();
    let mut result = Vec::with_capacity(mergedVC.getAlleles().len());
    result.push((reference.clone(), Vec::new()));
    result.extend(
        mergedVC
            .getAlternateAlleles()
            .iter()
            .filter(|a| !a.isSymbolic())
            .map(|a| (a.clone(), Vec::new())),
    );
    for h in haplotypes {
        if h.getDeterminedPosition()
            .is_some_and(|p| p != i64::from(loc))
        {
            continue;
        }
        let overlaps = h.getEventMap().getOverlappingEvents(loc);
        if overlaps.is_empty() {
            result[0].1.push(h);
            continue;
        }
        for event in overlaps {
            if event.getStart() != loc {
                if emitSpanningDels {
                    let index = match result.iter().position(|(a, _)| a == &Allele::SPAN_DEL) {
                        Some(i) => i,
                        None => {
                            result.push((Allele::SPAN_DEL, Vec::new()));
                            result.len() - 1
                        }
                    };
                    result[index].1.push(h);
                } else {
                    result[0].1.push(h);
                }
                // The first spanning event ends this haplotype's scan.
                break;
            }
            let refLength = event.refAllele().length();
            if refLength > reference.length() {
                continue;
            }
            let Some(target) = crate::gatk_variant_context_utils_native::createAlleleMapping(
                reference,
                event.refAllele(),
                event.altAllele(),
            )?
            else {
                continue;
            };
            if let Some((_, support)) = result.iter_mut().find(|(a, _)| a == target.as_ref()) {
                support.push(h);
            }
        }
    }
    Ok(result)
}

pub const EXT_COLLAPSED_TAG: &str = "XC";

/// Called only for the source-ordered active events after span replacement.
pub(crate) fn makeMergedVariantContext(
    vcs: &[VariantContext],
) -> HtsResult<Option<VariantContext>> {
    crate::gatk_variant_context_utils_native::simpleMerge(vcs)
}

#[path = "AssemblyBasedCallerUtils/phases.rs"]
mod phases;
pub use phases::{constructPhaseSetMapping, HaplotypeMapping, PhaseGroup, PhaseSetMapping};

use crate::failure::Failure;
use crate::gatk_vcf_constants::{HAPLOTYPE_CALLER_PHASING_GT_KEY, HAPLOTYPE_CALLER_PHASING_ID_KEY};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        GenotypeBuilder, GenotypesContext, VariantContextBuilder, VariantContextError,
    },
    vcf::VCFConstants,
};
use std::collections::BTreeSet;

fn phaseError(error: impl Into<VariantContextError>) -> Failure {
    let error = error.into();
    Failure(
        3,
        match error.getMessage() {
            Some(message) => format!("{}: {message}", error.className()),
            None => error.className().into(),
        },
    )
}

fn isSiteSpecificAltAllele(a: &Allele) -> bool {
    !(a.isReference() || a.isNonRefAllele() || a == &Allele::SPAN_DEL)
}

/// The caller supplies one event map per distinct called haplotype. Two
/// different haplotypes can have the same events and must stay distinct.
/// Only set operations on their indices are observable in phase assignment.
pub fn constructHaplotypeMapping(
    originalCalls: &[VariantContext],
    calledHaplotypes: &[Option<&EventMap>],
) -> HtsResult<HaplotypeMapping> {
    let mut support = Vec::with_capacity(originalCalls.len());
    for call in originalCalls {
        let mut specific = call
            .getAlternateAlleles()
            .iter()
            .filter(|a| isSiteSpecificAltAllele(a));
        let mut withAlt = BTreeSet::new();
        if let (Some(alt), None) = (specific.next(), specific.next()) {
            for (i, map) in calledHaplotypes.iter().enumerate() {
                let map = map.ok_or_else(missingEventMap)?;
                if map
                    .getEvents()
                    .any(|event| event.getStart() == call.getStart() && event.altAllele() == alt)
                {
                    withAlt.insert(i);
                }
            }
        }
        support.push(withAlt);
    }
    // A slice of owned contexts contains distinct objects, even if their
    // positions or alleles coincide.
    Ok(HaplotypeMapping {
        support,
        keys: (0..originalCalls.len()).collect(),
    })
}

fn createUniqueID(vc: &VariantContext) -> HtsResult<String> {
    // Java uses ALT[0] here, even if it is not the site-specific allele.
    Ok(format!(
        "{}_{}_{}",
        vc.getStart(),
        vc.getReference().getDisplayString(),
        vc.getAlternateAllele(0)
            .map_err(phaseError)?
            .getDisplayString()
    ))
}

fn phaseVC(
    vc: &VariantContext,
    id: &str,
    phaseGT: PhaseGroup,
    phaseSetID: i32,
) -> HtsResult<VariantContext> {
    let mut phased = GenotypesContext::withCapacity(vc.getNSamples()).map_err(phaseError)?;
    for g in vc.getGenotypes().iterator().map_err(phaseError)? {
        let mut alleles = g.getAlleles().to_vec();
        if g.isHet() && !isSiteSpecificAltAllele(&alleles[phaseGT.getAltAlleleIndex() as usize]) {
            alleles.reverse();
        }
        let mut builder = GenotypeBuilder::fromGenotype(g);
        builder
            .alleles(alleles)
            .phased(true)
            .attribute(HAPLOTYPE_CALLER_PHASING_ID_KEY, id)
            .map_err(phaseError)?
            .attribute(HAPLOTYPE_CALLER_PHASING_GT_KEY, phaseGT.getDescription())
            .map_err(phaseError)?
            .attribute(VCFConstants::PHASE_SET_KEY, phaseSetID)
            .map_err(phaseError)?;
        phased.add(builder.make()).map_err(phaseError)?;
    }
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.genotypes(phased);
    builder.makeOwned().map_err(phaseError)
}

pub fn constructPhaseGroups(
    mut calls: Vec<VariantContext>,
    mapping: &PhaseSetMapping,
    indexTo: usize,
) -> HtsResult<Vec<VariantContext>> {
    if calls.len() != mapping.len() {
        return Err(Failure(
            3,
            "Inconsistent call and phase mapping dimensions".into(),
        ));
    }
    for count in 0..indexTo {
        let mut members = mapping.iter().enumerate().filter_map(|(i, &entry)| {
            let (group, phase) = entry?;
            (group == count).then_some((i, phase))
        });
        let (Some(first), Some(second)) = (members.next(), members.next()) else {
            return Err(Failure(3,"java.lang.IllegalStateException: Somehow we have a group of phased variants that has fewer than 2 members".into()));
        };
        let id = createUniqueID(&calls[first.0])?;
        let pos = calls[first.0].getStart();
        for (index, phase) in [first, second].into_iter().chain(members) {
            calls[index] = phaseVC(&calls[index], &id, phase, pos)?;
        }
    }
    Ok(calls)
}

pub fn phaseCalls(
    calls: Vec<VariantContext>,
    calledHaplotypes: &[Option<&EventMap>],
) -> HtsResult<Vec<VariantContext>> {
    let support = constructHaplotypeMapping(&calls, calledHaplotypes)?;
    let mapping = constructPhaseSetMapping(&support);
    let count = mapping
        .iter()
        .flatten()
        .map(|entry| entry.0)
        .collect::<BTreeSet<_>>()
        .len();
    constructPhaseGroups(calls, &mapping, count)
}

fn missingEventMap() -> Failure {
    Failure(
        3,
        concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"org.broadinstitute.hellbender.utils.haplotype.EventMap.getEvents()\" ",
            "because the return value of ",
            "\"org.broadinstitute.hellbender.utils.haplotype.Haplotype.getEventMap()\" is null"
        )
        .into(),
    )
}

#[path = "AssemblyBasedCallerUtils/pileups.rs"]
mod pileups;
pub use pileups::{getPileupsOverReference, ReferenceEvidence};
#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
pub(crate) use pileups::forEachCoveredPileup;

#[path = "../../../utils/fragments/FragmentUtils.rs"]
mod fragment_utils;

/// Single-sample HC cleanOverlappingReadPairs, with empty SNV/indel
/// overrides. All reads are checked against the selected sample before
/// pairing, so an error cannot leave earlier fragments adjusted.
pub fn cleanOverlappingReadPairs(
    reads: &mut [ruhtsjdk::htsjdk::samtools::SAMRecord],
    sample: &str,
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    setConflictingToZero: bool,
) -> crate::failure::HtsResult<()> {
    for read in reads.iter() {
        let rg = crate::read_walker_native::library::read_group(read)?;
        if header.getReadGroup(rg).and_then(|group| group.getSample()) != Some(sample) {
            return Err(crate::queryname_sam::exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.util.List.add(Object)\" because the return value of \"java.util.Map.get(Object)\" is null",
            ));
        }
    }
    for (i, j) in crate::fragment_collection_native::createFromReads(reads)? {
        let (a, b) = reads.split_at_mut(j);
        fragment_utils::adjustQualsOfOverlappingPairedFragments(
            &mut a[i], &mut b[0], setConflictingToZero, None, None,
        )?;
    }
    Ok(())
}

#[path = "AssemblyBasedCallerUtils/finalize.rs"]
mod finalize;
pub(crate) use finalize::cleanOverlappingReadPairs as cleanOverlappingReadPairsForSamples;
pub(crate) const MINIMUM_READ_LENGTH_AFTER_TRIMMING: i32 = 10;
pub use finalize::{finalizeRegion, AssemblyRegionReads, FinalizationOptions};

/// Compare against the original merged site's alternates. A caller may
/// subsequently reduce the alleles for AF calculation, but the emission
/// gate also needs to know whether this original set was empty.
pub fn allelesConsistentWithGivenAlleles<'a>(
    givenAlleles: &[crate::haplotype_event_native::Event],
    mergedVC: &'a VariantContext,
) -> HashSet<&'a Allele> {
    if givenAlleles.is_empty() {
        return HashSet::new();
    }
    mergedVC.getAlternateAlleles().iter().filter(|allele| {
        givenAlleles.iter().any(|given| {
            allelesAreConsistent(given.refAllele(), given.altAllele(), mergedVC.getReference(), allele)
        })
    }).collect()
}

fn allelesAreConsistent(ref1: &Allele, alt1: &Allele, ref2: &Allele, alt2: &Allele) -> bool {
    if alt1.isSymbolic() || alt2.isSymbolic() || alt1.length()-ref1.length()!=alt2.length()-ref2.length() {
        return false;
    }
    // The original Arrays.copyOf always takes a prefix of the longer
    // alternate. Use a borrowed prefix, preserving HTSJDK basesMatch.
    if alt1.length() < alt2.length() {
        alt1.basesMatch(&alt2.getBases()[..alt1.length() as usize])
    } else {
        alt2.basesMatch(&alt1.getBases()[..alt2.length() as usize])
    }
}

#[path = "AssemblyBasedCallerUtils/bamout.rs"]
mod bamout;
pub(crate) use bamout::{appendSupportedAllele, annotateSelectedReadRegions};
pub use bamout::{
    annotateReadLikelihoodsWithRegions, annotateReadLikelihoodsWithSupportedAlleles,
    haplotypeAlignmentTiebreakingPriority, SUPPORTED_ALLELES_TAG,
    ALIGNMENT_REGION_TAG, CALLABLE_REGION_TAG,
};

#[path = "AssemblyBasedCallerUtils/reference.rs"]
mod reference;
pub use reference::{
    createReferenceHaplotype, getPaddedReferenceLoc, prepareAssemblyReference, AssemblyReference,
    REFERENCE_PADDING_FOR_ASSEMBLY,
};

#[path = "AssemblyBasedCallerUtils/assemble.rs"]
mod assemble;
pub use assemble::assembleReads;

/// PairHMM branch shared by the ordinary assembly callers. The bare engine
/// constructor selects scalar logless arithmetic. FASTEST_AVAILABLE selects
/// the Rust vector implementation when supported by the host.
pub fn createLikelihoodCalculationEngine(
    pcr: crate::pairhmm_likelihood_calculation_engine::PCRErrorModel,
    implementation: &str,
    native: crate::pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    invalid: impl FnOnce(&str) -> crate::failure::Failure,
) -> HtsResult<crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine> {
    use crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine;
    let engine = PairHMMLikelihoodCalculationEngine::new(10, Default::default(), pcr, 18, false, true)?;
    configurePairHMM(engine, implementation, native, invalid)
}

pub(crate) fn configurePairHMM(
    engine: crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    implementation: &str,
    native: crate::pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    invalid: impl FnOnce(&str) -> crate::failure::Failure,
) -> HtsResult<crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine> {
    let implementation = crate::pairhmm_native_argument_collection::resolve_implementation(implementation);
    match implementation {
        "LOGLESS_CACHING" => Ok(engine),
        "EXACT" => Ok(engine.withLog10PairHMM(true)),
        "ORIGINAL" => Ok(engine.withLog10PairHMM(false)),
        "AVX_LOGLESS_CACHING" | "AVX_LOGLESS_CACHING_OMP" => {
            engine.withNativeArguments(native, implementation != "AVX_LOGLESS_CACHING")
        }
        value => Err(invalid(value)),
    }
}
