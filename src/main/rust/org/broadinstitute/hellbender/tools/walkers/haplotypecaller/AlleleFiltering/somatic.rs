//! Remove unsupported alternatives before somatic genotyping. Active sets are
//! reset for each event component. Disabled haplotypes accumulate across sets.
#![allow(non_snake_case)]
use crate::{
    allele_filtering_mutect::{AlleleFilteringMutect, FilteringAllele},
    allele_likelihoods_native::{
        bestAllelesBreakingTies, newToOldAlleleIndexMap, SampleEvidenceLikelihoods,
    },
    assembly_based_caller_utils_native::ActiveHaplotype,
    called_haplotypes_native::MappedHaplotype,
    failure::HtsResult,
    haplotype_event_native::Event,
    haplotype_native::Haplotype,
    inverse_allele::InverseAllele,
    likelihood_matrix::LikelihoodMatrix,
    occurrence_matrix::OccurrenceMatrix,
    somatic_clustering_model::ln,
    somatic_genotyping_engine::SomaticGenotypingEngine,
    variant_walker_base_native::internal,
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::{hash_map::HashMap as OrderedMap, hash_set::HashSet as OrderedSet},
};
use std::fmt;

#[derive(Clone, Copy)]
pub(crate) struct Options {
    pub quality: f64,
    pub sor: f64,
    pub lone: bool,
}
#[derive(Clone, Copy)]
struct Column<'a>(&'a Event);
impl JavaEq for Column<'_> {
    fn java_equals(&self, rhs: &Self) -> bool {
        self.0 == rhs.0
    }
}
impl JavaHash for Column<'_> {
    fn java_hash(&self) -> i32 {
        let e = self.0;
        [
            e.getStart(),
            e.refAllele().hashCode(),
            e.altAllele().hashCode(),
        ]
        .into_iter()
        .fold(17i32, |h, v| h.wrapping_mul(37).wrapping_add(v))
    }
}
impl fmt::Display for Column<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.0.getContig(), self.0.getStart())
    }
}

fn equivalent(reference: &Haplotype, l: &Event, r: &Event) -> HtsResult<bool> {
    let apply = |x: &Event| {
        reference
            .insertAllele(x.refAllele(), x.altAllele(), x.getStart())?
            .ok_or_else(|| internal("Cannot place candidate allele on the reference haplotype"))
    };
    Ok(crate::base_utils::equalUpToHmerChange(
        apply(l)?.getBases(),
        apply(r)?.getBases(),
    ))
}

// Match the iteration order of HashSet(Collection), followed by removals.
fn activeOrder(haps: &[MappedHaplotype<'_>]) -> HtsResult<Vec<usize>> {
    let active = OrderedSet::fromCollection(haps.iter().copied()).map_err(internal)?;
    let mut order = Vec::new();
    for h in active.iter().map_err(internal)? {
        order.push(
            haps.iter()
                .position(|k| k.java_equals(h))
                .ok_or_else(|| internal("Missing active haplotype"))?,
        );
    }
    Ok(order)
}
fn finalOrder(haps: &[MappedHaplotype<'_>], disabled: &[bool]) -> HtsResult<Vec<usize>> {
    let mut keep = OrderedSet::new();
    for (i, &h) in haps.iter().enumerate() {
        if !disabled[i] {
            keep.add(h).map_err(internal)?;
        }
    }
    let mut map = OrderedMap::new();
    for &h in keep.iter().map_err(internal)? {
        let idx = haps
            .iter()
            .position(|a| a.java_equals(&h))
            .ok_or_else(|| internal("Missing retained haplotype"))?;
        map.put(h, idx).map_err(internal)?;
    }
    let result = map.values().map_err(internal)?.copied().collect();
    Ok(result)
}

fn scores(
    engine: &AlleleFilteringMutect<'_>,
    event: &Event,
    support: &[bool],
    active: &[bool],
    samples: &mut [SampleEvidenceLikelihoods],
    negative: &impl Fn(usize, usize) -> bool,
) -> HtsResult<(i32, f64)> {
    let alt = event.altAllele();
    let direct = InverseAllele::from(alt);
    let inverse = direct.of(true)?;
    let mut order = OrderedMap::new();
    order.put(direct, false).map_err(internal)?;
    order.put(inverse, true).map_err(internal)?;
    let flags = order
        .values()
        .map_err(internal)?
        .copied()
        .collect::<Vec<_>>();
    let reference = flags
        .iter()
        .position(|b| *b)
        .ok_or_else(|| internal("Missing inverse allele"))?;
    let alleles = flags
        .iter()
        .map(|&rev| {
            if rev {
                FilteringAllele::Inverse {
                    original: alt,
                    isReference: true,
                }
            } else {
                FilteringAllele::Direct(alt)
            }
        })
        .collect::<Vec<_>>();
    let indices = flags
        .iter()
        .map(|&rev| (0..support.len()).filter(move |&i| active[i] && support[i] != rev));
    let map = newToOldAlleleIndexMap(support.len(), indices, |&i| Some(i), |i| i.to_string())?;
    let reduced = samples
        .iter_mut()
        .map(|ll| ll.marginalize(&map, true))
        .collect::<HtsResult<Vec<_>>>()?;
    let views = reduced
        .iter()
        .map(|ll| ll.rows().iter().map(Vec::as_slice).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut matrices = Vec::new();
    let mut table = [0i32; 4];
    for (s, rows) in views.iter().enumerate() {
        let evidence = reduced[s].evidence();
        let m = LikelihoodMatrix::new(rows, evidence.len() as i32).map_err(internal)?;
        matrices.push(m);
        let mut counts = [0i32; 4];
        for (j, best) in bestAllelesBreakingTies(m, Some(reference), true).enumerate() {
            if best.isInformative() {
                let off = if best.allele == Some(reference) { 0 } else { 2 };
                counts[off + usize::from(negative(s, evidence[j]))] += 1;
            }
        }
        if counts.iter().sum::<i32>() > 1 {
            for i in 0..4 {
                table[i] += counts[i];
            }
        }
    }
    table[0] += table[2];
    table[1] += table[3];
    Ok((
        engine.getAlleleLikelihoodVsInverse(&matrices, &alleles)?,
        crate::strand_odds_ratio::native::calculateSOR(table, ln),
    ))
}
pub(crate) fn filterAlleles<'a>(
    haps: &[MappedHaplotype<'a>],
    samples: &mut [SampleEvidenceLikelihoods],
    engine: &SomaticGenotypingEngine,
    opt: Options,
    negative: impl Fn(usize, usize) -> bool,
) -> HtsResult<Vec<MappedHaplotype<'a>>> {
    let reference = haps
        .iter()
        .find(|h| h.haplotype.isReference())
        .ok_or_else(|| internal("Missing reference haplotype during allele filtering"))?
        .haplotype;
    let input = haps
        .iter()
        .enumerate()
        .map(|(i, h)| {
            (
                i,
                h.getEventMap().getEvents().map(Column).collect::<Vec<_>>(),
            )
        })
        .collect::<Vec<_>>();
    let matrix = OccurrenceMatrix::new(&input);
    let mut near = Vec::new();
    let mut related = Vec::new();
    for (l, r) in matrix.nonCoOcurringColumns() {
        let d = l.0.getStart().abs_diff(r.0.getStart());
        if d <= 3 {
            near.push((l, r));
        }
        if d <= 20 && equivalent(reference, l.0, r.0)? {
            related.push((l, r));
        }
    }
    related.extend(near);
    let groups = matrix.getIndependentSets(&related)?;
    let order = activeOrder(haps)?;
    let mut disabled = vec![false; haps.len()];
    let model = AlleleFilteringMutect::new(engine);
    for group in groups {
        let mut active = vec![true; haps.len()];
        loop {
            let mut alleles = Vec::new();
            for &id in &order {
                if active[id] {
                    for &c in &input[id].1 {
                        if group.iter().any(|item| item.0 == c.0) && !alleles.contains(&c.0) {
                            alleles.push(c.0);
                        }
                    }
                }
            }
            if alleles.is_empty() {
                break;
            }
            let mut rpl = Vec::new();
            let mut sor = Vec::new();
            let mut carriers = Vec::new();
            for &a in &alleles {
                let support = input
                    .iter()
                    .map(|(_, cols)| cols.iter().any(|c| c.0 == a))
                    .collect::<Vec<_>>();
                let (q, s) = scores(&model, a, &support, &active, samples, &negative)?;
                rpl.push(q);
                sor.push(s);
                carriers.push(support);
            }
            let Some(bad) = super::firstBadAllele(&rpl, &sor, opt.quality, opt.sor, opt.lone)
            else {
                break;
            };
            for (i, &remove) in carriers[bad].iter().enumerate() {
                if remove {
                    disabled[i] = true;
                    active[i] = false;
                }
            }
        }
    }
    let retained = finalOrder(haps, &disabled)?;
    let referenceIndex = retained
        .iter()
        .position(|&i| haps[i].haplotype.isReference());
    for ll in samples.iter_mut() {
        let values = retained.iter().map(|&i| ll.rows()[i].clone()).collect();
        *ll = SampleEvidenceLikelihoods::fromEvidence(
            values,
            ll.evidence().to_vec(),
            ll.filteredEvidence().to_vec(),
            referenceIndex,
        )?;
    }
    Ok(retained.iter().map(|&i| haps[i]).collect())
}
