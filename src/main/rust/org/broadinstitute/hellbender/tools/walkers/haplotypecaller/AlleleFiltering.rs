//! HaplotypeCaller's iterative removal of weak competing alleles.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    assembly_result::SharedHaplotype,
    haplotype_event::Event,
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    sample_list::SampleList,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::BTreeSet;

pub struct AlleleFiltering {
    pub prefilterQualThreshold: f32,
    pub prefilterSorThreshold: f32,
    pub filterLoneAlleles: bool,
    pub writeFilteringGraphs: bool,
}

pub struct FilteredHaplotypes {
    pub haplotypes: Vec<SharedHaplotype>,
    pub likelihoods: Vec<SampleEvidenceLikelihoods>,
    pub suspiciousLocations: BTreeSet<i32>,
}

fn getSortedIndexList(values: &[i32]) -> Vec<usize> {
    let mut indices: Vec<_> = (0..values.len()).collect();
    // Stream.sorted is stable. Both passes in identifyBadAlleles visit ties
    // in reverse encounter order, including the strand-bias pass.
    indices.sort_by_key(|&i| values[i]);
    indices
}

pub fn identifyBadAlleles(
    collectedRPLs: &[i32],
    collectedSORs: &[f64],
    qualThreshold: f64,
    sorThreshold: f64,
) -> Vec<usize> {
    let rplsIndices = getSortedIndexList(collectedRPLs);
    let mut result = Vec::new();
    for &i in rplsIndices.iter().rev() {
        if f64::from(collectedRPLs[i]) > -qualThreshold {
            result.push(i);
        } else {
            break;
        }
    }
    for &i in rplsIndices.iter().rev() {
        if collectedSORs[i] > sorThreshold && !result.contains(&i) {
            result.push(i);
        }
    }
    result
}

// The active set is HashSet(Collection), but the final subset starts as
// HashSet() and gets reinserted into a new HashMap by removeAllelesToSubset.
// Both the constructor and iteration order matter when scores are tied.
fn setOrder(
    env: &mut JNIEnv,
    hashes: &[i32],
    included: impl Iterator<Item = usize>,
    fromCollection: bool,
) -> HtsResult<Vec<usize>> {
    env.with_local_frame(24, |env| {
        let class = if fromCollection {
            "java/util/ArrayList"
        } else {
            "java/util/HashSet"
        };
        let entries = env.new_object(class, "()V", &[])?;
        for i in included {
            let token = crate::occurrence_matrix::key(env, i, hashes[i])?;
            let token = env.auto_local(token);
            invoke!(
                env,
                &entries,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*token).into()]
            )?;
        }
        let elements = if fromCollection {
            env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[(&entries).into()],
            )?
        } else {
            entries
        };
        let iterator = invoke!(env, &elements, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut order = Vec::with_capacity(hashes.len());
        while invoke!(env, &iterator, "hasNext", "()Z", &[])?.z()? {
            let token = invoke!(env, &iterator, "next", "()Ljava/lang/Object;", &[])?.l()?;
            order.push(crate::occurrence_matrix::index(env, &token)?);
            env.delete_local_ref(token)?;
        }
        Ok(order)
    })
}

impl AlleleFiltering {
    pub fn new(
        assemblyArgs:&crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    ) -> Self {
        Self {
            prefilterQualThreshold: assemblyArgs.prefilterQualThreshold,
            prefilterSorThreshold: assemblyArgs.prefilterSorThreshold,
            filterLoneAlleles: assemblyArgs.filterLoneAlleles,
            writeFilteringGraphs: assemblyArgs.writeFilteringGraphs,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn filterAlleles(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        readLikelihoods: Vec<SampleEvidenceLikelihoods>,
        reads: &[Vec<GlobalRef>],
        samples: &dyn SampleList,
        ploidy: i32,
        model: &IndependentSampleGenotypesModel<'_, '_>,
        activeWindowStart: i32,
    ) -> HtsResult<FilteredHaplotypes> {
        let mut suspiciousLocations = BTreeSet::new();
        let subset = self
            .subsetHaplotypesByAlleles(
                env,
                haplotypes,
                &readLikelihoods,
                reads,
                samples,
                ploidy,
                model,
                activeWindowStart,
                &mut suspiciousLocations,
            )
            .map_err(|error| {
                error.at_runtime(&[crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFiltering",
                    "filterAlleles",
                    "AlleleFiltering.java",
                    75,
                )])
            })?;
        let (haplotypes, likelihoods) = crate::allele_likelihoods::removeAllelesToSubset(
            env,
            haplotypes,
            readLikelihoods,
            &subset,
        )?;
        Ok(FilteredHaplotypes {
            haplotypes,
            likelihoods,
            suspiciousLocations,
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn subsetHaplotypesByAlleles(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[SharedHaplotype],
        readLikelihoods: &[SampleEvidenceLikelihoods],
        reads: &[Vec<GlobalRef>],
        samples: &dyn SampleList,
        ploidy: i32,
        model: &IndependentSampleGenotypesModel<'_, '_>,
        activeWindowStart: i32,
        suspiciousLocations: &mut BTreeSet<i32>,
    ) -> HtsResult<Vec<(usize, i32)>> {
        let borrowed = haplotypes.iter().map(|h| h.borrow()).collect::<Vec<_>>();
        let mut haplotypeAlleleMap = Vec::with_capacity(borrowed.len());
        let mut hashes = Vec::with_capacity(borrowed.len());
        for h in &borrowed {
            let map = h
                .getEventMap()
                .ok_or_else(|| Failure(3, "Missing haplotype event map".into()))?;
            haplotypeAlleleMap.push(map.getEvents().collect::<Vec<_>>());
            hashes.push(h.hashCode(env)?);
        }
        let clusters = independentAlleles(
            env,
            &borrowed,
            &haplotypeAlleleMap,
            &hashes,
            activeWindowStart,
        )?;
        let order = setOrder(env, &hashes, 0..haplotypes.len(), true)?;
        let mut disabledHaplotypes = vec![false; haplotypes.len()];
        let mut strands = crate::allele_filtering_hc::Strands::new(reads);
        for alleleSet in clusters {
            // Restart from the full set for each connected component. A
            // disabled haplotype can still support events in another one.
            let mut activeHaplotypes = vec![true; haplotypes.len()];
            let mut support = vec![vec![false; haplotypes.len()]; alleleSet.len()];
            let mut eventIndices = vec![Vec::new(); haplotypes.len()];
            for (h, events) in haplotypeAlleleMap.iter().enumerate() {
                for e in events {
                    for (i, other) in alleleSet.iter().enumerate() {
                        if e.getStart() == other.getStart()
                            && (std::ptr::eq(*e, *other) || e.equals(env, other)?)
                        {
                            eventIndices[h].push(i);
                            support[i][h] = true;
                            break;
                        }
                    }
                }
            }
            if self.writeFilteringGraphs && alleleSet.len() > 1 {
                let matrix = getInteractionMatrix(
                    env,
                    &alleleSet,
                    &eventIndices,
                    &support,
                    haplotypes,
                    readLikelihoods,
                    samples,
                    ploidy,
                    model,
                )
                .map_err(|e| {
                    e.at_runtime(&[crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFiltering",
                    "subsetHaplotypesByAlleles", "AlleleFiltering.java", 142,
                )])
                })?;
                printInteractionGraph(env, &alleleSet, &matrix)?;
            }
            loop {
                let mut activeAlleles = Vec::new();
                let mut seen = vec![false; alleleSet.len()];
                for &h in &order {
                    if activeHaplotypes[h] {
                        for &i in &eventIndices[h] {
                            if !seen[i] {
                                activeAlleles.push(i);
                                seen[i] = true;
                            }
                        }
                    }
                }
                if activeAlleles.is_empty() {
                    break;
                }
                let mut rpls = Vec::with_capacity(activeAlleles.len());
                let mut sors = Vec::with_capacity(activeAlleles.len());
                for &i in &activeAlleles {
                    let (rpl, sor) = crate::allele_filtering_hc::scoreWithStrands(
                        env,
                        alleleSet[i],
                        &activeHaplotypes,
                        &support[i],
                        haplotypes,
                        readLikelihoods,
                        &mut strands,
                        samples,
                        ploidy,
                        model,
                    )?;
                    rpls.push(rpl);
                    sors.push(sor);
                }
                let candidates = identifyBadAlleles(
                    &rpls,
                    &sors,
                    f64::from(self.prefilterQualThreshold),
                    f64::from(self.prefilterSorThreshold),
                );
                let stringent = identifyBadAlleles(&rpls, &sors, 1.0, f64::from(i32::MAX));
                if !candidates.is_empty() {
                    suspiciousLocations
                        .extend(activeAlleles.iter().map(|&i| alleleSet[i].getStart()));
                }
                let remove = (!candidates.is_empty()
                    && (activeAlleles.len() > 1 || self.filterLoneAlleles))
                    || (activeAlleles.len() == 1 && !stringent.is_empty());
                if !remove {
                    break;
                }
                let Some(&first) = candidates.first() else {
                    return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: The thresholds for stringent allele filtering should always be higher than for the relaxed one".into()));
                };
                let candidateToDisable = activeAlleles[first];
                for (h, &carries) in support[candidateToDisable].iter().enumerate() {
                    if carries && activeHaplotypes[h] {
                        disabledHaplotypes[h] = true;
                        activeHaplotypes[h] = false;
                    }
                }
            }
        }
        let kept = setOrder(
            env,
            &hashes,
            (0..haplotypes.len()).filter(|&h| !disabledHaplotypes[h]),
            false,
        )?;
        Ok(kept.into_iter().map(|i| (i, hashes[i])).collect())
    }
}

fn findReferenceHaplotype<'a, 'b>(
    haplotypes: &'a [std::cell::Ref<'b, crate::haplotype::Haplotype>],
) -> Option<&'a crate::haplotype::Haplotype> {
    haplotypes.iter().find(|h| h.isReference()).map(|h| &**h)
}

fn filterByDistance(
    env: &mut jni::JNIEnv,
    columns: &[&crate::haplotype_event::Event],
    pairs: &[(usize, usize)],
    minDist: i32,
    maxDist: i32,
) -> crate::reference_types::HtsResult<Vec<(usize, usize)>> {
    use crate::{instance_method::invoke, logging_utils, reference_types::HtsResult};
    env.with_local_frame(24, |env| -> HtsResult<_> {
        let logger = logging_utils::getLogger(
            env,
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFiltering",
        )?;
        let debug = invoke!(env, &logger, "isDebugEnabled", "()Z", &[])?.z()?;
        let mut trace = |pattern: &str| -> HtsResult<()> {
            if debug {
                // Both messages in the original report the input size.
                let n = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[(pairs.len() as i32).into()],
                    )?
                    .l()?;
                let msg = logging_utils::formatJava(env, pattern, &[&n])?;
                invoke!(
                    env,
                    &logger,
                    "debug",
                    "(Ljava/lang/String;)V",
                    &[(&msg).into()]
                )?;
            }
            Ok(())
        };
        trace("FBD: input %d pairs ")?;
        let result = pairs
            .iter()
            .copied()
            .filter(|&(i, j)| {
                let distance = columns[i]
                    .getStart()
                    .wrapping_sub(columns[j].getStart())
                    .wrapping_abs();
                distance <= maxDist && distance >= minDist
            })
            .collect();
        trace("FBD: output %d pairs ")?;
        Ok(result)
    })
}

fn filterSameUpToHmerPairs(
    env: &mut jni::JNIEnv,
    columns: &[&crate::haplotype_event::Event],
    pairs: &[(usize, usize)],
    refHaplotype: Option<&crate::haplotype::Haplotype>,
    _activeWindowStart: i32,
) -> crate::reference_types::HtsResult<Vec<(usize, usize)>> {
    use crate::reference_types::Failure;
    let mut result = Vec::new();
    for &(i, j) in pairs {
        let h=refHaplotype.ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.haplotype.Haplotype.insertAllele(htsjdk.variant.variantcontext.Allele, htsjdk.variant.variantcontext.Allele, int)\" because \"refHaplotype\" is null".into()))?;
        let insert = |env: &mut jni::JNIEnv, n: usize| {
            let e = columns[n];
            h.insertAllele(env, e.refAllele(), e.altAllele(), e.getStart())
        };
        let a = insert(env, i)?;
        let b = insert(env, j)?;
        let missing = |side: &str| {
            Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.haplotype.Haplotype.getBases()\" because the return value of \"org.apache.commons.lang3.tuple.Pair.get{side}()\" is null"))
        };
        let left = a.as_ref().ok_or_else(|| missing("Left"))?.getBases();
        let right = b.as_ref().ok_or_else(|| missing("Right"))?.getBases();
        if crate::base_utils::equalUpToHmerChangeWithJvm(env, left, right)? {
            result.push((i, j));
        }
    }
    Ok(result)
}

fn independentAlleles<'a>(
    env: &mut jni::JNIEnv,
    haplotypes: &[std::cell::Ref<'_, crate::haplotype::Haplotype>],
    events: &[Vec<&'a crate::haplotype_event::Event>],
    hashes: &[i32],
    activeWindowStart: i32,
) -> crate::reference_types::HtsResult<Vec<Vec<&'a crate::haplotype_event::Event>>> {
    use crate::occurrence_matrix::{rowOrder, OccurrenceMatrix};
    let mut byHash = std::collections::HashMap::<i32, Vec<usize>>::new();
    let mut rows = Vec::new();
    let mut merged = Vec::with_capacity(events.len());
    for (i, h) in haplotypes.iter().enumerate() {
        merged.push(Vec::new());
        if events[i].is_empty() {
            continue;
        }
        let hash = hashes[i];
        let bucket = byHash.entry(hash).or_default();
        let row = bucket
            .iter()
            .copied()
            .find(|&j| h.equals(&haplotypes[j]))
            .unwrap_or_else(|| {
                bucket.push(i);
                rows.push((i, hash));
                i
            });
        merged[row].extend_from_slice(&events[i]);
    }
    let order = rowOrder(env, &rows)?;
    let matrix = OccurrenceMatrix::new(env, &merged, &order)?;
    let pairs = matrix.nonCoOcurringColumns();
    let close = filterByDistance(env, &matrix.colNames, &pairs, 0, 3)?;
    let near = filterByDistance(env, &matrix.colNames, &pairs, 0, 20)?;
    let mut edges = filterSameUpToHmerPairs(
        env,
        &matrix.colNames,
        &near,
        findReferenceHaplotype(haplotypes),
        activeWindowStart,
    )?;
    edges.extend(close);
    matrix.getIndependentSets(env, &edges)
}

pub(crate) fn getAlleleLikelihoodMatrix<'a>(
    env: &mut JNIEnv,
    event: &Event,
    enabled: &[bool],
    supports: &[bool],
    haplotypes: &[SharedHaplotype],
    likelihoods: &'a [SampleEvidenceLikelihoods],
) -> HtsResult<(
    crate::allele_likelihoods::MarginalizedLikelihoods<'a>,
    usize,
)> {
    use crate::inverse_allele::InverseAllele;
    if enabled.len() != haplotypes.len() || supports.len() != haplotypes.len() {
        return Err(Failure(3, "Mismatched allele filtering mask length".into()));
    }
    let alt = env.new_global_ref(event.altAllele())?;
    let inverse = InverseAllele::Original(alt.clone()).of(env, true)?;
    // DefaultingMap extends HashMap. Both entries are inserted even when a
    // group is empty. Integer carries the exact hash of the distinct inverse
    // key, leaving traversal and collisions to the running JDK.
    let refRow = env.with_local_frame(8, |env| -> HtsResult<usize> {
        let map = env.new_object("java/util/HashMap", "()V", &[])?;
        let hash = inverse.hashCode(env)?;
        let key = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[hash.into()],
            )?
            .l()?;
        for entry in [alt.as_obj(), &key] {
            invoke!(
                env,
                &map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[entry.into(), entry.into()]
            )?;
        }
        let keys = invoke!(env, &map, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, &keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let first = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        Ok(usize::from(env.is_same_object(&first, alt.as_obj())?))
    })?;
    // The masks already address the original rows. Walking them once gives
    // the same order and uniqueness as the two upstream BitSets.
    let mut alleles = vec![inverse.allele().clone(), alt];
    alleles.swap(0, refRow);
    let mut groups = [Vec::new(), Vec::new()];
    for (i, &active) in enabled.iter().enumerate() {
        if active {
            groups[refRow ^ usize::from(supports[i])].push(i);
        }
    }
    // HaplotypeCaller's ordinary PairHMM uses log10 likelihoods.
    Ok((
        crate::allele_likelihoods::marginalizeByIndex(
            env,
            haplotypes.len(),
            likelihoods,
            alleles,
            &groups,
            false,
        )?,
        refRow,
    ))
}

pub(crate) fn getAlleleSOR(
    env: &mut JNIEnv,
    likelihoods: &crate::allele_likelihoods::MarginalizedLikelihoods,
    refRow: usize,
    strands: &mut crate::allele_filtering_hc::Strands,
) -> HtsResult<f64> {
    use crate::{
        allele_likelihoods::bestAllelesBreakingTies, likelihood_matrix::LikelihoodMatrix,
        strand_bias_test::passesMinimumThreshold, strand_odds_ratio::calculateSOR,
    };
    let mut table = [0i32; 4];
    for (s, sample) in likelihoods.samples.iter().enumerate() {
        let n = sample.evidence.len();
        let rows = [&sample.values[0][..n], &sample.values[1][..n]];
        let matrix = LikelihoodMatrix::new(&rows, n as i32).map_err(|e| Failure(3, e.into()))?;
        let mut counts = [0i32; 4];
        let best = bestAllelesBreakingTies(env, matrix, Some(refRow), likelihoods.isNaturalLog)?;
        for (call, &id) in best.zip(&sample.evidence) {
            if call.isInformative() {
                // StrandBiasTest compares InverseAllele with the inverse
                // allele, never equals(other, ignoreReferenceState=true).
                if let Some(row) = call.allele {
                    let offset = 2 * usize::from(row != refRow);
                    counts[offset + usize::from(strands.reverse(env, s, id)?)] += 1;
                }
            }
        }
        if passesMinimumThreshold(counts, 1) {
            for (dst, count) in table.iter_mut().zip(counts) {
                *dst = dst.wrapping_add(count);
            }
        }
    }
    // StrandBiasTest.getContingencyTableWrtAll uses all reads for row 0.
    table[0] = table[0].wrapping_add(table[2]);
    table[1] = table[1].wrapping_add(table[3]);
    Ok(calculateSOR(env, table)?)
}

/// Graph export is optional. None of the additional likelihood evaluations
/// are made in filterAlleles unless writeFilteringGraphs was specified.
struct InteractionMatrix {
    initialRPLs: Vec<i32>,
    vertexOrder: Vec<usize>,
    edges: Vec<(usize, usize, i32)>,
}

fn mapOrder(
    env: &mut JNIEnv,
    hashes: &[i32],
    entries: impl Iterator<Item = usize>,
) -> HtsResult<Vec<usize>> {
    let rows = entries.map(|i| (i, hashes[i])).collect::<Vec<_>>();
    crate::occurrence_matrix::rowOrder(env, &rows)
}

#[allow(clippy::too_many_arguments)]
fn getInteractionMatrix(
    env: &mut JNIEnv,
    alleles: &[&Event],
    eventIndices: &[Vec<usize>],
    support: &[Vec<bool>],
    haplotypes: &[SharedHaplotype],
    readLikelihoods: &[SampleEvidenceLikelihoods],
    samples: &dyn SampleList,
    ploidy: i32,
    model: &IndependentSampleGenotypesModel<'_, '_>,
) -> HtsResult<InteractionMatrix> {
    let hashes = alleles
        .iter()
        .map(|event| event.hashCode(env))
        .collect::<HtsResult<Vec<_>>>()?;
    let allAlleles = mapOrder(env, &hashes, eventIndices.iter().flatten().copied())?;
    let vertexOrder = mapOrder(env, &hashes, allAlleles.iter().copied())?;
    let mut initialRPLs = vec![0; alleles.len()];
    let enabled = vec![true; haplotypes.len()];
    let project = |env: &mut JNIEnv, i: usize, active: &[bool]| {
        getAlleleLikelihoodMatrix(
            env,
            alleles[i],
            active,
            &support[i],
            haplotypes,
            readLikelihoods,
        )
    };
    // Only the initial RPL stream runs at lines 495–496. The later
    // interaction vectors call the same scorer from a different site.
    for &i in &allAlleles {
        let (matrix, row) = project(env, i, &enabled)?;
        initialRPLs[i] = crate::allele_filtering_hc::getAlleleLikelihoodVsInverse(
            env, &matrix, row, samples, ploidy, model,
        )
        .map_err(|e| {
            crate::allele_filtering_hc::rplStreamError(
                e,
                "lambda$getInteractionMatrix$41",
                495,
                "getInteractionMatrix",
                496,
            )
        })?;
    }
    let score = |env: &mut JNIEnv, i: usize, active: &[bool]| {
        let (matrix, row) = project(env, i, active)?;
        crate::allele_filtering_hc::getAlleleLikelihoodVsInverse(
            env, &matrix, row, samples, ploidy, model,
        )
    };
    // Both initialRPLsMap and the outer interaction map are built by
    // inserting allAlleles in order. Reusing the component's HashSet order
    // changes the order of colliding Event keys in the exported graph.
    let mut rows = vec![Vec::new(); alleles.len()];
    for from in allAlleles {
        rows[from] =
            getInteractionVector(env, &hashes, &vertexOrder, from, &support[from], &score)?;
    }
    let mut edges = Vec::new();
    for &from in &vertexOrder {
        for &(to, value) in &rows[from] {
            let diff = value.wrapping_sub(initialRPLs[to]);
            if diff < 0 {
                edges.push((from, to, diff));
            }
        }
    }
    Ok(InteractionMatrix {
        initialRPLs,
        vertexOrder,
        edges,
    })
}

fn getInteractionVector(
    env: &mut JNIEnv,
    hashes: &[i32],
    allAlleles: &[usize],
    disabled: usize,
    supports: &[bool],
    score: &impl Fn(&mut JNIEnv, usize, &[bool]) -> HtsResult<i32>,
) -> HtsResult<Vec<(usize, i32)>> {
    let enabled = supports.iter().map(|present| !*present).collect::<Vec<_>>();
    // Evaluate in initialRPLsMap.keySet() order before iterating the
    // newly populated rplsWithoutAlleleMap.
    let targets = allAlleles.iter().copied().filter(|&i| i != disabled);
    let mut scores = vec![0; hashes.len()];
    for to in targets.clone() {
        scores[to] = score(env, to, &enabled)?;
    }
    Ok(mapOrder(env, hashes, targets)?
        .into_iter()
        .map(|to| (to, scores[to]))
        .collect())
}

fn interactionMatrixToGraph<'j>(
    env: &mut JNIEnv<'j>,
    alleles: &[&Event],
    m: &InteractionMatrix,
) -> HtsResult<(JObject<'j>, JObject<'j>)> {
    let class = env.find_class("org/jgrapht/graph/DefaultWeightedEdge")?;
    let graph = env.new_object(
        "org/jgrapht/graph/DefaultDirectedWeightedGraph",
        "(Ljava/lang/Class;)V",
        &[(&class).into()],
    )?;
    let labels = env.new_object("java/util/HashMap", "()V", &[])?;
    let vertices = alleles
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let display = e.toString(env)?;
            let name = env.new_string(display)?;
            let rpl = env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[m.initialRPLs[i].into()],
                )?
                .l()?;
            let label = crate::logging_utils::formatJava(env, "%s = %d", &[&name, &rpl])?;
            env.delete_local_ref(name)?;
            env.delete_local_ref(rpl)?;
            env.new_object(
                "java/lang/StringBuilder",
                "(Ljava/lang/String;)V",
                &[(&label).into()],
            )
            .map_err(Failure::from)
        })
        .collect::<HtsResult<Vec<_>>>()?;
    for &idx in &m.vertexOrder {
        invoke!(
            env,
            &graph,
            "addVertex",
            "(Ljava/lang/Object;)Z",
            &[(&vertices[idx]).into()]
        )?;
    }
    for &(from, to, diff) in &m.edges {
        env.with_local_frame(12, |env| -> HtsResult<()> {
            let edge = invoke!(
                env,
                &graph,
                "addEdge",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&vertices[from]).into(), (&vertices[to]).into()]
            )?
            .l()?;
            invoke!(
                env,
                &graph,
                "setEdgeWeight",
                "(Ljava/lang/Object;D)V",
                &[(&edge).into(), (diff as f64).into()]
            )?;
            let weight = invoke!(
                env,
                &graph,
                "getEdgeWeight",
                "(Ljava/lang/Object;)D",
                &[(&edge).into()]
            )?
            .d()?;
            let label = env
                .call_static_method(
                    "java/lang/String",
                    "valueOf",
                    "(D)Ljava/lang/String;",
                    &[weight.into()],
                )?
                .l()?;
            invoke!(
                env,
                &labels,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&edge).into(), (&label).into()]
            )?;
            Ok(())
        })?;
    }
    Ok((graph, labels))
}

// Bind Map.get to JGraphT's ComponentNameProvider for the weight labels.
// The JDK supplies the adapter, without a generated GATK class.
fn edgeNames<'j>(env: &mut JNIEnv<'j>, labels: &JObject) -> HtsResult<JObject<'j>> {
    let object = env.find_class("java/lang/Object")?;
    let map = env.find_class("java/util/Map")?;
    let lookup = env
        .call_static_method(
            "java/lang/invoke/MethodHandles",
            "publicLookup",
            "()Ljava/lang/invoke/MethodHandles$Lookup;",
            &[],
        )?
        .l()?;
    let methodType = env
        .call_static_method(
            "java/lang/invoke/MethodType",
            "methodType",
            "(Ljava/lang/Class;Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
            &[(&object).into(), (&object).into()],
        )?
        .l()?;
    let get = env.new_string("get")?;
    let handle=env.call_method(&lookup,"findVirtual","(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",&[(&map).into(),(&get).into(),(&methodType).into()])?.l()?;
    let bound = env
        .call_method(
            handle,
            "bindTo",
            "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
            &[labels.into()],
        )?
        .l()?;
    let provider = env.find_class("org/jgrapht/io/ComponentNameProvider")?;
    Ok(env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
            &[(&provider).into(), (&bound).into()],
        )?
        .l()?)
}

fn printInteractionGraph(
    env: &mut JNIEnv,
    alleles: &[&Event],
    matrix: &InteractionMatrix,
) -> HtsResult<()> {
    env.with_local_frame(64+8*alleles.len() as i32,|env|->HtsResult<()>{
        let (graph,labels)=interactionMatrixToGraph(env,alleles,matrix)?;
        let id=env.new_object("org/jgrapht/io/IntegerComponentNameProvider","()V",&[])?;
        let vertex=env.new_object("org/jgrapht/io/StringComponentNameProvider","()V",&[])?;
        let edge=edgeNames(env,&labels)?;
        let exporter=env.new_object("org/jgrapht/io/DOTExporter","(Lorg/jgrapht/io/ComponentNameProvider;Lorg/jgrapht/io/ComponentNameProvider;Lorg/jgrapht/io/ComponentNameProvider;)V",&[(&id).into(),(&vertex).into(),(&edge).into()])?;
        let contig=env.new_string(alleles[0].getContig())?;
        let start=alleles.iter().map(|e|e.getStart()).min().expect("nonempty cluster");
        let end=alleles.iter().map(|e|e.getStart()).max().expect("nonempty cluster");
        let lo=env.call_static_method("java/lang/Integer","valueOf","(I)Ljava/lang/Integer;",&[start.into()])?.l()?;
        let hi=env.call_static_method("java/lang/Integer","valueOf","(I)Ljava/lang/Integer;",&[end.into()])?.l()?;
        let filename=crate::logging_utils::formatJava(env,"allele.interaction.%s.%d-%d.dot",&[&contig,&lo,&hi])?;
        let writer=env.new_object("java/io/FileWriter","(Ljava/lang/String;)V",&[(&filename).into()])?;
        invoke!(env,&exporter,"exportGraph","(Lorg/jgrapht/Graph;Ljava/io/Writer;)V",&[(&graph).into(),(&writer).into()])?;
        invoke!(env,&writer,"close","()V",&[])?;
        Ok(())
    })
}
