//! Mutect haplotype equivalence, edit distances and allele dominance.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::{
        HAPLOTYPE_COMPLEXITY_KEY, HAPLOTYPE_DOMINANCE_KEY, HAPLOTYPE_EQUIVALENCE_COUNTS_KEY,
    },
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::lang::{integer::toString, j_str::JStr};
use std::collections::HashMap;

pub fn getKeyNames() -> [&'static str; 3] {
    [
        HAPLOTYPE_EQUIVALENCE_COUNTS_KEY,
        HAPLOTYPE_COMPLEXITY_KEY,
        HAPLOTYPE_DOMINANCE_KEY,
    ]
}

/// Borrow a single biallelic Event from the haplotype's EventMap.
#[derive(Clone, Copy)]
pub struct EventRef<'a> {
    pub start: i32,
    pub end: i32,
    pub reference: &'a Allele,
    pub alternate: &'a Allele,
}
pub struct HaplotypeRef<'a> {
    /// Haplotype.getBaseString() is ASCII for assembled bases.
    pub bases: &'a [u8],
    /// In EventMap order, with one event per start.
    pub events: &'a [EventRef<'a>],
}
pub struct AssemblyComplexity {
    pub equivalenceCounts: Vec<i32>,
    pub editDistances: Vec<i32>,
    pub haplotypeDominance: Vec<f64>,
}

/// The first result of EventMap.getOverlappingEvents. An insertion excludes a
/// deletion ending exactly here, not a deletion spanning the current site.
fn firstOverlappingEvent<'a>(hap: &HaplotypeRef<'a>, position: i32) -> Option<EventRef<'a>> {
    let overlap = hap
        .events
        .iter()
        .take_while(|e| e.start <= position)
        .filter(|e| e.end >= position);
    let insertion = overlap
        .clone()
        .any(|e| e.reference.length() == 1 && e.alternate.length() > 1);
    overlap.copied().find(|e| {
        !(insertion && e.reference.length() > 1 && e.alternate.length() == 1 && e.end == position)
    })
}

fn equalBasesExcludingSuffix(event: &[u8], variant: &[u8], suffix: i32) -> bool {
    (event.len() as i32).wrapping_add(suffix) == variant.len() as i32 && variant.starts_with(event)
}

fn containsAltAllele(
    event: Option<EventRef>,
    position: i32,
    reference: &Allele,
    alternate: &Allele,
) -> bool {
    event.is_some_and(|e| {
        e.start == position
            && equalBasesExcludingSuffix(
                e.alternate.getBases(),
                alternate.getBases(),
                reference.length().wrapping_sub(e.reference.length()),
            )
    })
}

fn uniqueVariants(first: &HaplotypeRef, second: &HaplotypeRef, excludedPosition: i32) -> i32 {
    first
        .events
        .iter()
        .filter(|event| {
            if event.start == excludedPosition {
                return false;
            }
            match second
                .events
                .binary_search_by_key(&event.start, |v| v.start)
            {
                Err(_) => true,
                Ok(index) => {
                    let other = second.events[index];
                    event.reference != other.reference || event.alternate != other.alternate
                }
            }
        })
        .count() as i32
}
fn editDistance(a: &HaplotypeRef, b: &HaplotypeRef, exclude: i32) -> i32 {
    uniqueVariants(a, b, exclude).wrapping_add(uniqueVariants(b, a, exclude))
}

/// `bestAlleles` contains haplotype indices for every fragment from
/// bestAllelesBreakingTies(). Non-informative fragments also count here.
pub fn annotate(
    position: i32,
    reference: &Allele,
    alternates: &[Allele],
    haplotypes: &[HaplotypeRef],
    referenceIndex: Option<usize>,
    bestAlleles: impl IntoIterator<Item = usize>,
    germlineMode: bool,
) -> HtsResult<AssemblyComplexity> {
    let mut support = vec![0i32; haplotypes.len()];
    for i in bestAlleles {
        let count = support.get_mut(i).ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Best haplotype absent from likelihoods",
            )
        })?;
        *count = count.wrapping_add(1);
    }
    // The Java grouping key concatenates event starts and allele strings
    // directly. Adding separators would change equivalence classes.
    let mut groups = HashMap::<JStr, i32>::new();
    let mut overlap = Vec::with_capacity(haplotypes.len());
    for (hap, &count) in haplotypes.iter().zip(&support) {
        let mut key = JStr::new();
        for event in hap.events.iter().filter(|e| e.start != position) {
            key.push_jstr(&toString(event.start));
            key.push_str(&event.alternate.getBaseString());
        }
        let n = groups.entry(key).or_insert(0);
        *n = n.wrapping_add(count);
        overlap.push(firstOverlappingEvent(hap, position));
    }
    let mut equivalenceCounts: Vec<_> = groups.into_values().collect();
    equivalenceCounts.sort_unstable_by(|a, b| b.cmp(a));
    let mut bySupport: Vec<_> = (0..haplotypes.len()).collect();
    bySupport.sort_by(|&a, &b| {
        support[b]
            .cmp(&support[a])
            .then_with(|| haplotypes[a].bases.cmp(haplotypes[b].bases))
    });
    let (first, second) = if germlineMode {
        let Some(i) = referenceIndex.filter(|&i| i < haplotypes.len()) else {
            return Err(exception(
                "java.lang.IndexOutOfBoundsException",
                "Missing reference haplotype",
            ));
        };
        (i, None)
    } else {
        let &first = bySupport.first().ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let second = bySupport
            .get(1)
            .copied()
            .filter(|&i| support[i] >= support[first] / 2);
        (first, second)
    };

    let mut editDistances = Vec::with_capacity(alternates.len());
    let mut haplotypeDominance = Vec::with_capacity(alternates.len());
    for alt in alternates {
        if alt.isSymbolic() || alt.getBases().first() == Some(&b'*') {
            editDistances.push(0);
            haplotypeDominance.push(0.);
            continue;
        }
        let mut supported = bySupport
            .iter()
            .copied()
            .filter(|&i| containsAltAllele(overlap[i], position, reference, alt));
        let top = supported
            .next()
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        let distance = |i: usize| editDistance(&haplotypes[i], &haplotypes[top], position);
        let mut best = distance(first);
        if let Some(i) = second {
            best = best.min(distance(i));
        }
        editDistances.push(best);
        // The first supporting haplotype in descending order has maxCount.
        let maxCount = support[top];
        let sum = supported.fold(i64::from(maxCount), |s, i| s + i64::from(support[i]));
        haplotypeDominance.push(if maxCount == 0 {
            1. / haplotypes.len() as f64
        } else {
            f64::from(maxCount) / sum as f64
        });
    }
    Ok(AssemblyComplexity {
        equivalenceCounts,
        editDistances,
        haplotypeDominance,
    })
}
