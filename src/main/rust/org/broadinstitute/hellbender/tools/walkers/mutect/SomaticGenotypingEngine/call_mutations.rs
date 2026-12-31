//! SomaticGenotypingEngine.callMutations for assembled, realigned reads.
//! The traversal supplies the current region's feature records in file order.
use super::{SomaticGenotypingEngine, SomaticSample};
use crate::{
    allele_likelihoods_native::{
        addNonReferenceAllele, bestAllelesBreakingTies, groupSelectedEvidence,
        newToOldAlleleIndexMap, AlleleProjection, GroupedEvidence, MarginalizedEvidence,
        MarginalizedReads, SampleEvidenceLikelihoods,
    },
    assembly_based_caller_utils_native::{self as assembly, ActiveHaplotype},
    called_haplotypes_native::{CalledHaplotypeSet, CalledHaplotypes, MappedHaplotype},
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
    gatk_variant_context_utils_native::trimAlleles,
    gatk_vcf_constants as keys,
    haplotype_caller_genotyping_engine_native::marginalizeForGenotyping,
    haplotype_event_map_native::EventMap,
    haplotype_event_native::Event,
    likelihood_matrix::LikelihoodMatrix,
    m2_argument_collection::M2ArgumentCollection,
    math_utils::logToLog10,
    mutect2_engine::emitReferenceConfidence,
    reference_confidence_utils_native::addNonRefSymbolicAllele,
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMRecord,
    variant::variantcontext::{
        Allele, GenotypesContext, VariantAttribute, VariantContext, VariantContextBuilder,
    },
};
use std::{
    borrow::Borrow,
    collections::HashSet,
    f64::consts::{LN_10, LOG10_E},
};

/// Reads, likelihoods and sample names are in the same order. The two resource
/// slices are restricted to the current region, not the entire contig.
pub struct SomaticRegion<'a> {
    pub sampleNames: &'a [&'a str],
    pub activeRegionWindow: &'a SimpleInterval,
    pub contigLength: i32,
    pub givenAlleles: &'a [Event],
    pub germlineResource: &'a [VariantContext],
    pub panelOfNormals: &'a [VariantContext],
    pub informativeReadOverlapMargin: i32,
    pub phredScaledGlobalReadMismappingRate: i32,
}

fn matrix<'a>(rows: &'a [&'a [f64]], n: usize) -> HtsResult<LikelihoodMatrix<'a>> {
    LikelihoodMatrix::new(rows, i32::try_from(n).map_err(internal)?).map_err(illegalArgument)
}

impl SomaticGenotypingEngine {
    #[allow(clippy::too_many_arguments)]
    fn genotypeSomaticSite(
        &self,
        merged: &VariantContext,
        alleles: &[Allele],
        fragments: &[MarginalizedEvidence<'_, '_>],
        normal: &[bool],
        args: &M2ArgumentCollection,
        region: &SomaticRegion<'_>,
        somatic: &mut HashSet<Event>,
        random: &mut impl FnMut() -> f64,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        let (mut normals, mut tumors) = (Vec::new(), Vec::new());
        for (fragment, &is_normal) in fragments.iter().zip(normal) {
            if is_normal {
                normals.push(fragment);
            } else {
                tumors.push(fragment);
            }
        }
        let hasNormal = !normals.is_empty();
        let tumor = Self::combinedLikelihoodMatrix(&tumors, alleles)?;
        let control = Self::combinedLikelihoodMatrix(&normals, alleles)?;
        let tumorRows = tumor.borrowedRows();
        let normalRows = control.borrowedRows();
        let tlod = self.somaticLogOdds(
            matrix(&tumorRows, tumor.evidence().len())?,
            alleles,
            tumor.evidence(),
        )?;
        let normalMatrix = matrix(&normalRows, control.evidence().len())?;
        let nlod = Self::diploidAltLogOdds(normalMatrix, alleles)?;
        let nalod = self.somaticLogOdds(normalMatrix, alleles, control.evidence())?;
        let forced = assembly::allelesConsistentWithGivenAlleles(region.givenAlleles, merged);
        let considerGermline =
            args.genotypeGermlineSites && random() < args.genotypeGermlineSitesFraction;
        let mut emitted = vec![merged.getReference().clone()];
        let mut pass = false;
        for alt in merged.getAlternateAlleles() {
            let requested = forced.contains(alt);
            let detected = tlod.getAlt(alt)? > args.getEmissionLogOdds();
            if !detected && !requested {
                continue;
            }
            let absent = !hasNormal || nlod.getAlt(alt)? > args.normalLog10Odds * LN_10;
            if absent && detected {
                somatic.insert(Event::new(
                    merged.getContig(),
                    merged.getStart(),
                    merged.getReference(),
                    alt,
                )?);
            }
            pass |= absent || requested || considerGermline;
            emitted.push(alt.clone());
        }
        // A single passing allele retains all tumor candidates at a mixed site.
        if !pass {
            return Ok(None);
        }
        let sameStart = |v: &VariantContext| {
            v.getStart() == merged.getStart() && v.getContig() == merged.getContig()
        };
        let germline = region
            .germlineResource
            .iter()
            .filter(|v| sameStart(v))
            .collect::<Vec<_>>();
        let attrs = Self::getNegativeLogPopulationAFAnnotation(
            &germline,
            &emitted,
            args.getDefaultAlleleFrequency(),
            warn,
        )?;
        let mut builder = VariantContextBuilder::fromVariant(merged);
        builder.alleles(emitted.clone()).attributes(&attrs);
        for (name, odds) in [
            (keys::TUMOR_LOG_10_ODDS_KEY, &tlod),
            (keys::NORMAL_ARTIFACT_LOG_10_ODDS_KEY, &nalod),
            (keys::NORMAL_LOG_10_ODDS_KEY, &nlod),
        ] {
            if !hasNormal && name != keys::TUMOR_LOG_10_ODDS_KEY {
                continue;
            }
            let scores = emitted[1..]
                .iter()
                .map(|a| odds.getAlt(a).map(|v| logToLog10(v, LOG10_E)))
                .collect::<HtsResult<Vec<_>>>()?;
            builder.attribute(name, VariantAttribute::Doubles(scores));
        }
        if region.panelOfNormals.iter().any(sameStart) {
            builder.attribute(keys::IN_PON_KEY, true);
        }
        let rows = fragments
            .iter()
            .map(|f| f.rows().iter().map(Vec::as_slice).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let samples = fragments
            .iter()
            .enumerate()
            .map(|(i, f)| {
                Ok(SomaticSample {
                    name: region.sampleNames[i],
                    normal: normal[i],
                    matrix: matrix(&rows[i], f.evidence().len())?,
                    evidence: f.evidence(),
                })
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let genotypes = Self::addGenotypes(&samples, alleles, &emitted)?;
        builder.genotypes(GenotypesContext::fromGenotypes(
            genotypes.into_iter().map(Into::into).collect(),
        ));
        Ok(Some(builder.makeOwned().map_err(internal)?))
    }

    /// Likelihoods must be in natural log units. The annotation callback receives
    /// the trimmed read and fragment projections, the full haplotype fragments and
    /// the original allele fragments for training-data consumers, in that order.
    #[allow(clippy::too_many_arguments)]
    pub fn callMutations<'h, R: Borrow<SAMRecord>>(
        &self,
        haplotypes: &[MappedHaplotype<'h>],
        likelihoods: &mut [SampleEvidenceLikelihoods],
        reads: &[&[R]],
        args: &M2ArgumentCollection,
        region: &SomaticRegion<'_>,
        random: impl FnMut() -> f64,
        mut annotate: impl FnMut(
            VariantContext,
            &[MarginalizedReads<'_>],
            &[MarginalizedEvidence<'_, '_>],
            &[GroupedEvidence<'_>],
            &[MarginalizedEvidence<'_, '_>],
        ) -> HtsResult<VariantContext>,
        warn: impl FnMut(&str),
    ) -> HtsResult<CalledHaplotypes<'h>> {
        self.callMutationsWithPosition(
            haplotypes,
            likelihoods,
            reads,
            args,
            region,
            random,
            |call, reads, trimmed, _, groups, fragments| {
                annotate(call, reads, trimmed, groups, fragments)
            },
            warn,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn callMutationsWithPosition<'h, R: Borrow<SAMRecord>>(
        &self,
        haplotypes: &[MappedHaplotype<'h>],
        likelihoods: &mut [SampleEvidenceLikelihoods],
        reads: &[&[R]],
        args: &M2ArgumentCollection,
        region: &SomaticRegion<'_>,
        mut random: impl FnMut() -> f64,
        mut annotate: impl FnMut(
            VariantContext,
            &[MarginalizedReads<'_>],
            &[MarginalizedEvidence<'_, '_>],
            i32,
            &[GroupedEvidence<'_>],
            &[MarginalizedEvidence<'_, '_>],
        ) -> HtsResult<VariantContext>,
        mut warn: impl FnMut(&str),
    ) -> HtsResult<CalledHaplotypes<'h>> {
        if likelihoods.is_empty() {
            return Err(illegalArgument("likelihoods have no samples"));
        }
        if likelihoods.len() != reads.len() || reads.len() != region.sampleNames.len() {
            return Err(illegalArgument("Sample and read counts differ"));
        }
        let normal: Vec<_> = region
            .sampleNames
            .iter()
            .map(|name| args.isNormalSample(name))
            .collect();
        if normal.iter().all(|&x| x) {
            return Err(illegalArgument("No tumor sample"));
        }
        let reference = haplotypes.iter().position(|h| h.haplotype.isReference());
        let mut support = vec![0usize; haplotypes.len()];
        let mut groups = Vec::with_capacity(reads.len());
        for (sample, records) in likelihoods.iter_mut().zip(reads) {
            if sample.rows().len() != haplotypes.len() {
                return Err(illegalArgument("Haplotype and likelihood counts differ"));
            }
            if region.phredScaledGlobalReadMismappingRate > 0 {
                let cap = f64::from(region.phredScaledGlobalReadMismappingRate) * (-LN_10 / 10.0);
                sample.normalizeLikelihoods(cap, true)?;
            }
            let active = sample
                .evidence()
                .iter()
                .map(|&i| {
                    records
                        .get(i)
                        .map(|r| r.borrow())
                        .ok_or_else(|| illegalArgument("Missing read for likelihood column"))
                })
                .collect::<HtsResult<Vec<&SAMRecord>>>()?;
            let rows = sample.rows().iter().map(Vec::as_slice).collect::<Vec<_>>();
            let m = matrix(&rows, active.len())?;
            for best in bestAllelesBreakingTies(m, reference, true) {
                if let Some(i) = best.allele {
                    support[i] += 1;
                }
            }
            groups.push(groupSelectedEvidence(
                &active,
                m,
                true,
                args.independentMates,
                &mut warn,
            )?);
        }
        let mut calls = Vec::new();
        let mut supporting = CalledHaplotypeSet::default();
        let mut somatic = HashSet::new();
        let starts =
            EventMap::getEventStartPositions(haplotypes.iter().map(ActiveHaplotype::getEventMap));
        let span = region.activeRegionWindow;
        for loc in starts {
            if loc < span.getStart() || loc > span.getEnd() {
                continue;
            }
            let events = assembly::getVariantsFromActiveHaplotypes(loc, haplotypes, false)?;
            let Some(mut merged) = assembly::makeMergedVariantContext(&events)? else {
                continue;
            };
            if emitReferenceConfidence(args) {
                merged = addNonRefSymbolicAllele(merged)?;
            }
            let mapper = assembly::createAlleleMapper(&merged, loc, haplotypes, true)?;
            let map = newToOldAlleleIndexMap(
                haplotypes.len(),
                mapper.iter().map(|(_, hs)| hs.iter().copied()),
                |h: &&MappedHaplotype<'_>| {
                    haplotypes.iter().position(|x| x.haplotype == h.haplotype)
                },
                |h| String::from_utf8_lossy(h.haplotype.getBases()).into_owned(),
            )?;
            let interval =
                SimpleInterval::new(Some(merged.getContig()), merged.getStart(), merged.getEnd())
                    .map_err(internal)?;
            let overlap = interval
                .expandWithinContig(region.informativeReadOverlapMargin, region.contigLength)
                .map_err(internal)?
                .ok_or_else(|| illegalArgument("Site outside contig"))?;
            let mut fragments = groups
                .iter()
                .map(|g| g.marginalize(&map))
                .collect::<HtsResult<Vec<_>>>()?;
            for f in &mut fragments {
                f.retainOverlap(&overlap);
            }
            let mut alleles = mapper.iter().map(|(a, _)| a.clone()).collect::<Vec<_>>();
            if emitReferenceConfidence(args) {
                addNonReferenceAllele(&mut fragments, &mut alleles, &Allele::NON_REF_ALLELE)?;
            }
            let Some(raw) = self.genotypeSomaticSite(
                &merged,
                &alleles,
                &fragments,
                &normal,
                args,
                region,
                &mut somatic,
                &mut random,
                &mut warn,
            )?
            else {
                continue;
            };
            let untrimmed = raw.getAlleles().to_vec();
            let call = trimAlleles(raw, true, true)?;
            let trimMap = newToOldAlleleIndexMap(
                alleles.len(),
                untrimmed.iter().map(std::iter::once),
                |a| alleles.iter().position(|x| x == *a),
                |a| a.getDisplayString().to_string(),
            )?;
            // Reuse the overlap-filtered fragment matrix, including any NON_REF row.
            let trimmed = fragments
                .iter()
                .map(|f| f.marginalize(&trimMap))
                .collect::<HtsResult<Vec<_>>>()?;
            let mut byRead =
                marginalizeForGenotyping(likelihoods, &map, reads, &overlap, false, false, true)?;
            if emitReferenceConfidence(args) {
                let mut original = mapper.iter().map(|(a, _)| a.clone()).collect::<Vec<_>>();
                addNonReferenceAllele(&mut byRead, &mut original, &Allele::NON_REF_ALLELE)?;
            }
            for r in &mut byRead {
                r.project(&trimMap)?;
            }
            let annotated = annotate(
                call,
                &byRead,
                &trimmed,
                merged.getStart(),
                &groups,
                &fragments,
            )?;
            supporting.addAll(&untrimmed, &mapper)?;
            calls.push(annotated);
        }
        let (calls, called) = CalledHaplotypes::finish(calls, supporting, true)?.intoParts();
        let mut output = Vec::with_capacity(calls.len());
        for call in calls {
            let mut counts = Vec::new();
            for alt in call.getAlternateAlleles() {
                let event =
                    Event::new(call.getContig(), call.getStart(), call.getReference(), alt)?;
                // A stable descending sort takes the first haplotype on a tie.
                let best = haplotypes
                    .iter()
                    .enumerate()
                    .filter(|(_, h)| h.getEventMap().getEvents().any(|e| *e == event))
                    .max_by_key(|(i, _)| (support[*i], std::cmp::Reverse(*i)));
                if let Some((_, h)) = best {
                    counts.push(
                        h.getEventMap()
                            .getEvents()
                            .filter(|e| somatic.contains(*e))
                            .count() as i32,
                    );
                }
            }
            let mut builder = VariantContextBuilder::fromOwnedVariant(call);
            if counts.is_empty() {
                builder.attribute(keys::EVENT_COUNT_IN_HAPLOTYPE_KEY, VariantAttribute::Null);
            } else {
                builder.attribute(
                    keys::EVENT_COUNT_IN_HAPLOTYPE_KEY,
                    VariantAttribute::Integers(counts),
                );
            }
            builder.attribute(
                keys::EVENT_COUNT_IN_REGION_KEY,
                VariantAttribute::Integer(somatic.len() as i32),
            );
            output.push(builder.makeOwned().map_err(internal)?);
        }
        CalledHaplotypes::new(output, called)
    }
}
