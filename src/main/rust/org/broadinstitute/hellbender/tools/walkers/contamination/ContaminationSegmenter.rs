//! ContaminationSegmenter.java. Segment endpoints are inclusive het positions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    kernel_segmenter::findChangepoints,
    pileup_summary_native::PileupSummary,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use commons_math::special::fast_exp_35;
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};

pub(crate) type Segment<'a> = Vec<&'a PileupSummary>;

pub(crate) fn findSegments(sites: &[PileupSummary]) -> HtsResult<Vec<Segment<'_>>> {
    // Collectors.groupingBy uses HashMap.computeIfAbsent, not HashMap.put.
    let mut contigs = StringValueMap::default();
    for site in sites {
        contigs.compute_if_absent(Some(JStr::from(site.contig.as_str())), |_| Vec::new()).push(site);
    }
    let mut result = Vec::new();
    for group in contigs.values() {
        findContigSegments(group, &mut result)?;
    }
    Ok(result)
}

fn findContigSegments<'a>(sites: &[&'a PileupSummary], segments: &mut Vec<Segment<'a>>) -> HtsResult<()> {
    let hets: Vec<_> = sites.iter().copied()
        .filter(|site| (0.1..=0.9).contains(&site.getAltFraction()))
        .collect();
    if hets.is_empty() {
        return Ok(());
    }
    let maf = |site: &PileupSummary| {
        let f = site.getAltFraction();
        f.min(1. - f)
    };
    let kernel = |x: &&PileupSummary, y: &&PileupSummary| {
        let d = maf(x) - maf(y);
        fast_exp_35(-(d * d) / (2. * 0.025))
    };
    let breaks = findChangepoints(&hets, 10, kernel, 100, &[50], 1., 1., true)?;
    let mut first = 0;
    for last in breaks.into_iter().chain(std::iter::once(hets.len() - 1)) {
        let start = hets[first].position;
        let end = hets[last].position;
        SimpleInterval::new(Some(&hets[first].contig), start, end)
            .map_err(|e| exception(e.class, e.message))?;
        // The detector contains all sites, not just the segmenting het sites.
        let mut segment: Segment<'_> = sites.iter().copied()
            .filter(|site| (start..=end).contains(&site.position)).collect();
        segment.sort_unstable_by_key(|site| site.position);
        // OverlapDetector returns a HashSet ordered by JVM object identity
        // for ties. Equal rows are interchangeable, unequal rows are not.
        if segment.windows(2).any(|w| {
            let (a, b) = (w[0], w[1]);
            a.position == b.position && (a.refCount != b.refCount || a.altCount != b.altCount
                || a.otherAltsCount != b.otherAltsCount
                || a.alleleFrequency.to_bits() != b.alleleFrequency.to_bits())
        }) {
            return Err(Failure(69, "Cannot reproduce JVM identity order for different pileups at the same locus".into()));
        }
        segments.push(segment);
        first = last + 1;
    }
    Ok(())
}
