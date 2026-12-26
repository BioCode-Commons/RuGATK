//! Canonical SV interval, allele and genotype selection. Do not precompute
//! carrier counts or CN quality: GATK only reads them to resolve ties.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    reference_context_native::ReferenceContext,
    sv_call_record::{ActiveCall as Call, SVCallRecord},
    sv_call_record_utils::argument,
    sv_cluster_engine::Item,
    sv_stratification_engine::gatk,
    variant_context_getters_native::getAttributeAsInt,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantAttribute as Value, VariantContext as VC,
    VariantContextBuilder as Builder,
};
use std::{
    cmp::Ordering,
    collections::{HashMap, HashSet},
    rc::Rc,
    sync::Arc,
};

#[derive(Clone, Copy)]
pub(crate) enum BreakpointSummaryStrategy {
    Representative,
    Mean,
    Median,
    MinMax,
    MaxMin,
}
#[derive(Clone, Copy)]
pub(crate) struct CanonicalSVCollapser {
    pub(crate) breakpointSummaryStrategy: BreakpointSummaryStrategy,
    pub(crate) mostSpecific: bool,
}
fn distance(v: &Call, start: i32, end: i32) -> i32 {
    (v.site.getStart() - start)
        .abs()
        .wrapping_add((v.positionB - end).abs())
}
fn getRepresentativeRecord<'a>(items: &[&'a Call], start: i32, end: i32) -> &'a Call {
    items
        .iter()
        .copied()
        .min_by(|a, b| {
            distance(a, start, end)
                .cmp(&distance(b, start, end))
                .then_with(|| {
                    a.site
                        .getID()
                        .encode_utf16()
                        .cmp(b.site.getID().encode_utf16())
                })
        })
        .expect("non-empty cluster")
}
fn carriers(v: &Call) -> HtsResult<usize> {
    let mut count = 0;
    for genotype in v.site.getGenotypes().iterator().map_err(internal)? {
        count += usize::from(v.isCarrier(genotype)?);
    }
    Ok(count)
}
fn getDistance(v: &Call, items: &[&Call]) -> i64 {
    items
        .iter()
        .map(|item| {
            i64::from((v.site.getStart() - item.site.getStart()).abs())
                + i64::from((v.positionB - item.positionB).abs())
        })
        .sum()
}
fn getRepresentativeIntervalItem<'a>(items: &[&'a Call]) -> HtsResult<&'a Call> {
    let quality = |v: &Call| {
        if v.site.hasLog10PError() {
            v.site.getLog10PError()
        } else {
            0.0
        }
    };
    let evidence = |v: &Call| {
        let e = v.site.getAttributeAsStringList("EVIDENCE", None);
        let present = |key: &str| e.iter().any(|val| val.as_deref() == Some(key));
        (present("SR"), present("PE"))
    };
    let mut best = items[0];
    for &c in &items[1..] {
        let mut compare = quality(best)
            .total_cmp(&quality(c))
            .then_with(|| evidence(c).cmp(&evidence(best)));
        if compare == Ordering::Equal {
            let n = carriers(best)?;
            compare = carriers(c)?
                .cmp(&n)
                .then_with(|| getDistance(best, items).cmp(&getDistance(c, items)))
                .then_with(|| {
                    best.site
                        .getID()
                        .encode_utf16()
                        .cmp(c.site.getID().encode_utf16())
                });
        }
        if compare == Ordering::Greater {
            best = c;
        }
    }
    Ok(best)
}
fn collapseInterval(items: &[&Call], strategy: BreakpointSummaryStrategy) -> HtsResult<(i32, i32)> {
    use BreakpointSummaryStrategy::*;
    let first = items[0];
    if items.len() > 1 {
        if items
            .iter()
            .any(|v| v.site.getContig() != first.site.getContig())
        {
            return Err(gatk(
                "Cannot collapse intervals with multiple position A contigs",
            ));
        }
        if items.iter().any(|v| v.contigB != first.contigB) {
            return Err(gatk(
                "Cannot collapse intervals with multiple position B contigs",
            ));
        }
    }
    let (start, end) = if items.len() == 1 || matches!(strategy, Representative) {
        let v = getRepresentativeIntervalItem(items)?;
        (v.site.getStart(), v.positionB)
    } else {
        let mut starts = items.iter().map(|v| v.site.getStart()).collect::<Vec<_>>();
        let mut ends = items.iter().map(|v| v.positionB).collect::<Vec<_>>();
        starts.sort_unstable();
        ends.sort_unstable();
        let last = starts.len() - 1;
        let mean = |xs: &[i32]| {
            (xs.iter().map(|&x| i64::from(x)).sum::<i64>() as f64 / xs.len() as f64).round() as i32
        };
        match strategy {
            Mean => (mean(&starts), mean(&ends)),
            Median => (starts[last / 2], ends[last / 2]),
            MinMax => (starts[0], ends[last]),
            MaxMin => (starts[last], ends[0]),
            Representative => unreachable!(),
        }
    };
    Ok((
        start,
        if first.svType == Type::INS {
            start
        } else if first.isIntrachromosomal() {
            end.max(start)
        } else {
            end
        },
    ))
}

fn getRepresentativeGenotype<'a>(genotypes: &[&'a Arc<Genotype>]) -> HtsResult<&'a Arc<Genotype>> {
    let alt = |g: &Genotype| {
        g.getAlleles()
            .iter()
            .filter(|a| a.isNonReference() && a.isCalled())
            .count()
    };
    let called = |g: &Genotype| g.getAlleles().iter().filter(|a| a.isCalled()).count();
    let delta = |g: &Genotype| -> HtsResult<i32> {
        let expected = getAttributeAsInt(g, "ECN", 0)?;
        Ok(expected
            .wrapping_sub(getAttributeAsInt(g, "CN", 0)?)
            .wrapping_abs())
    };
    let deletion = |g: &Genotype| -> HtsResult<bool> {
        let expected = getAttributeAsInt(g, "ECN", 0)?;
        Ok(getAttributeAsInt(g, "CN", expected)? < expected)
    };
    let mut best = genotypes[0];
    for &g in &genotypes[1..] {
        let (na, nb) = (alt(best), alt(g));
        let mut order = (na != 0)
            .cmp(&(nb != 0))
            .then_with(|| called(best).cmp(&called(g)));
        if order == Ordering::Equal {
            order = getAttributeAsInt(best, "GQ", 0)?
                .cmp(&getAttributeAsInt(g, "GQ", 0)?)
                .then(nb.cmp(&na));
        }
        if order == Ordering::Equal {
            order = getAttributeAsInt(best, "CNQ", 0)?.cmp(&getAttributeAsInt(g, "CNQ", 0)?);
        }
        if order == Ordering::Equal {
            let a = delta(best)?;
            order = delta(g)?.cmp(&a);
        }
        if order == Ordering::Equal {
            order = deletion(best)?.cmp(&deletion(g)?);
        }
        if order == Ordering::Less {
            best = g;
        }
    }
    Ok(best)
}
fn collapseAllGenotypes(
    items: &[&Call],
    reference: &Allele,
    alts: &[Allele],
) -> HtsResult<Vec<Arc<Genotype>>> {
    let mut selected = Vec::new();
    if items.len() == 1 {
        selected.extend(items[0].site.getGenotypes().iterator().map_err(internal)?);
    } else {
        let mut samples = HashMap::<&str, Vec<&Arc<Genotype>>>::new();
        let mut names = Vec::new();
        for c in items {
            for g in c.site.getGenotypes().iterator().map_err(internal)? {
                let key = g.getSampleName().ok_or("Missing sample name")?;
                let e = samples.entry(key).or_insert_with(|| {
                    names.push(key);
                    Vec::new()
                });
                e.push(g);
            }
        }
        let buckets = (samples.len() * 4 / 3).max(16).next_power_of_two();
        names.sort_by_key(|s| {
            let h = s
                .encode_utf16()
                .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(c.into()));
            ((h ^ (h >> 16)) as usize) & (buckets - 1)
        });
        for name in names {
            selected.push(getRepresentativeGenotype(&samples[name])?);
        }
    }
    let alt = |a: &Allele| a.isCalled() && a.isNonReference();
    let harmonize = selected
        .iter()
        .any(|g| g.getAlleles().iter().any(|a| alt(a) && !alts.contains(a)));
    if harmonize && alts.len() != 1 {
        return Err(gatk(
            "Multi-allelic variants with subtyped alleles are not supported.",
        ));
    }
    let mut out = Vec::with_capacity(selected.len());
    for g in selected {
        // Calls read from the input are immutable throughout clustering.
        // Reuse a whole genotype only when the builder would preserve
        // every allele and would not normalize its filter string.
        if !matches!(g.getFilters(), Some("" | "PASS"))
            && g.getAlleles().iter().all(|a| {
                if a.isReference() {
                    a == reference
                } else {
                    !harmonize || !alt(a) || *a == alts[0]
                }
            })
        {
            out.push(Arc::clone(g));
            continue;
        }
        let mut b = GenotypeBuilder::fromGenotype(g);
        b.alleles(
            g.getAlleles()
                .iter()
                .map(|a| {
                    if a.isReference() {
                        reference.clone()
                    } else if harmonize && alt(a) {
                        alts[0].clone()
                    } else {
                        a.clone()
                    }
                })
                .collect::<Vec<_>>(),
        );
        out.push(Arc::new(b.into_genotype()));
    }
    Ok(out)
}
fn constructBndAllele(v: &Call, end: i32, reference: &Allele) -> HtsResult<Allele> {
    let strands = v.strands.as_deref().unwrap_or_default().as_bytes();
    let first = *strands
        .first()
        .ok_or_else(|| argument("First breakend strand cannot be null"))?;
    let second = *strands
        .get(1)
        .ok_or_else(|| argument("Second breakend strand cannot be null"))?;
    let bracket = if second == b'+' { ']' } else { '[' };
    let other = format!("{bracket}{}:{end}{bracket}", v.contigB);
    let base = reference.getBaseString();
    let text = if first == b'+' {
        base + &other
    } else {
        other + &base
    };
    Allele::createAlternate(text).map_err(internal)
}
fn collapseAltAlleles(items: &[&Call], mostSpecific: bool) -> HtsResult<Vec<Allele>> {
    let mut alts = items
        .iter()
        .flat_map(|v| v.site.getAlternateAlleles().iter().cloned())
        .collect::<Vec<_>>();
    alts.sort();
    alts.dedup();
    if alts.len() <= 1 {
        return Ok(alts);
    }
    for a in &alts {
        if !a.isSymbolic() || a.isBreakpoint() || a.isSingleBreakend() || a.isReference() {
            return Err(argument(format!(
                "Cannot collapse non-symbolic allele: {}",
                a.getDisplayString()
            )));
        }
    }
    if alts.iter().all(|a| {
        a == &Allele::SV_SIMPLE_CNV || a == &Allele::SV_SIMPLE_DEL || a == &Allele::SV_SIMPLE_DUP
    }) {
        return Ok(if alts.contains(&Allele::SV_SIMPLE_CNV) {
            vec![Allele::SV_SIMPLE_CNV]
        } else {
            vec![Allele::SV_SIMPLE_DEL, Allele::SV_SIMPLE_DUP]
        });
    }
    let texts = alts
        .iter()
        .map(|a| a.getDisplayString().replace(['<', '>'], ""))
        .collect::<Vec<_>>();
    let parts = texts
        .iter()
        .map(|s| s.trim_end_matches(':').split(':').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let tokens = if mostSpecific {
        collapseAltAllelesMostSpecific(&parts)
    } else {
        collapseAltAllelesCommon(&parts)
    };
    Ok(vec![Allele::createAlternate(format!(
        "<{}>",
        tokens.join(":")
    ))
    .map_err(internal)?])
}

fn collapseAltAllelesCommon<'a, 'b>(parts: &'a [Vec<&'b str>]) -> &'a [&'b str] {
    let first = &parts[0];
    let mut size = 0;
    for (i, token) in first.iter().enumerate() {
        for other in &parts[1..] {
            if other.get(i) == Some(token) {
                size = i + 1;
            } else {
                return &first[..size];
            }
        }
    }
    &first[..size]
}

fn collapseAltAllelesMostSpecific<'a, 'b>(parts: &'a [Vec<&'b str>]) -> &'a [&'b str] {
    let mut index = 0;
    let mut size = 0;
    for i in 0..parts.iter().map(Vec::len).max().unwrap_or_default() {
        let mut subtype = None;
        for (j, part) in parts.iter().enumerate() {
            if let Some(token) = part.get(i) {
                if subtype.is_none() {
                    subtype = Some(token);
                    index = j;
                    size = i + 1;
                } else if subtype != Some(token) {
                    return &part[..i];
                }
            }
        }
    }
    &parts[index][..size]
}

const FLAGS: [&str; 2] = ["BOTHSIDES_SUPPORT", "HIGH_SR_BACKGROUND"];
fn collapseAttributes(items: &[&Call]) -> (Value, [bool; 2]) {
    let mut ids = items.iter().map(|c| c.site.getID()).collect::<Vec<_>>();
    ids.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let ids = Value::List(ids.into_iter().map(Value::from).collect());
    let flags = FLAGS.map(|key| {
        items
            .iter()
            .any(|v| matches!(v.site.getAttribute(key), Some(Value::Boolean(true))))
    });
    (ids, flags)
}

impl CanonicalSVCollapser {
    pub(crate) fn collapse(
        &self,
        mut sources: Vec<Rc<Item>>,
        reference: &mut ReferenceContext,
        group: Option<&str>,
    ) -> HtsResult<Call> {
        let records = sources
            .iter()
            .map(|item| item.call.as_ref())
            .collect::<Vec<_>>();
        let items = &records[..];
        let allDepth = items.iter().all(|v| v.depthOnly);
        let precise = items
            .iter()
            .filter(|v| allDepth || !v.depthOnly)
            .copied()
            .collect::<Vec<_>>();
        let (start, end) = collapseInterval(&precise, self.breakpointSummaryStrategy)?;
        let rep = getRepresentativeRecord(&precise, start, end);
        let svType = if items.iter().all(|v| v.svType == rep.svType) {
            rep.svType
        } else if items
            .iter()
            .all(|v| matches!(v.svType, Type::DEL | Type::DUP | Type::CNV))
        {
            Type::CNV
        } else {
            return Err(argument("Incompatible SV types found in cluster"));
        };
        let length = SVCallRecord::inferLength(svType, start, end, rep.length);
        let mut algorithms = items
            .iter()
            .flat_map(|v| v.site.getAttributeAsStringList("ALGORITHMS", None))
            .flatten()
            .collect::<Vec<_>>();
        algorithms.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        algorithms.dedup();
        let depthOnly = algorithms.len() == 1 && algorithms[0] == "depth";
        let refAllele = Allele::createByte(reference.getBase(rep.site.getContig(), start)?, true)
            .map_err(internal)?;
        let alts = if svType == Type::BND {
            vec![constructBndAllele(rep, end, &refAllele)?]
        } else {
            collapseAltAlleles(items, self.mostSpecific)?
        };
        // A singleton whose alleles and filters are unchanged has an
        // immutable genotype collection already validated by the input codec.
        let unchanged = items.len() == 1
            && rep.site.getReference() == &refAllele
            && rep.site.getAlternateAlleles() == alts.as_slice()
            && rep
                .site
                .getGenotypes()
                .iterator()
                .map_err(internal)?
                .all(|g| !matches!(g.getFilters(), Some("" | "PASS")));
        let genotypes = if unchanged {
            None
        } else {
            Some(collapseAllGenotypes(items, &refAllele, &alts)?)
        };

        let filters = items
            .iter()
            .flat_map(|c| c.site.getFilters().iter().cloned())
            .collect::<HashSet<_>>();
        let count = items.len();
        let (ids, flags) = collapseAttributes(items);
        let contigB = rep.contigB.clone();
        let subtype = rep.subtype.clone();
        let strands = if svType == Type::CNV {
            None
        } else {
            rep.strands.clone()
        };
        let intervals = rep.intervals.clone();
        let i = items
            .iter()
            .position(|&v| std::ptr::eq(v, rep))
            .expect("representative belongs to cluster");
        // A record can belong to several maximal cliques. Move its potentially
        // large INFO map only once all other clusters have released it.
        let mut b = match Rc::try_unwrap(sources.swap_remove(i)) {
            Ok(item) => Builder::fromOwnedVariant(Rc::unwrap_or_clone(item.call).site),
            Err(shared) => Builder::fromVariant(&shared.call.site),
        };
        if let Some(name) = group {
            // Each engine handles one stratum. Neither linkage nor genotype
            // selection reads STRAT, so attach it to the emitted site once.
            b.attribute("STRAT", Value::List(vec![Value::from(name)]));
        }
        let finalEnd = if matches!(svType, Type::BND | Type::CTX) {
            start
        } else {
            end
        };
        let mut alleles = vec![refAllele];
        alleles.extend(alts);
        b.start(start.into()).stop(finalEnd.into()).alleles(alleles);
        if let Some(gs) = genotypes {
            b.genotypeList(gs);
        }
        b.attribute("END", finalEnd).attribute(
            "ALGORITHMS",
            Value::List(algorithms.into_iter().map(Value::String).collect()),
        );
        if matches!(svType, Type::BND | Type::CTX) {
            b.attribute("END2", end);
        }
        b.attribute("MEMBERS", ids);
        for (name, flag) in FLAGS.into_iter().zip(flags) {
            b.rmAttribute(name);
            if flag {
                b.attribute(name, Value::Boolean(true));
            }
        }
        if filters.is_empty() {
            b.unfiltered();
        } else {
            b.filters(filters);
        }
        if count > 1 {
            b.log10PError(VC::NO_LOG10_PERROR);
        }
        Ok(Call {
            site: b.makeOwned().map_err(internal)?,
            positionB: end,
            contigB,
            svType,
            length,
            depthOnly,
            subtype,
            strands,
            intervals,
        })
    }
}
