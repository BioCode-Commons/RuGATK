//! Remove query overlaps, interpret a contig, and group supporting evidence by
//! its complete canonical representation before annotating the variant.
#![allow(non_snake_case)]
use crate::{
    basic_reference::BasicReference,
    cpx_canonical::{unhandled, CpxVariantCanonicalRepresentation as Canon},
    cpx_inducing_contig::{interval, list, CpxVariantInducingAssemblyContig as Event},
    failure::{Failure, HtsResult},
    gatksv_vcf_constants as V,
    simple_interval::SimpleInterval,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval as Aln,
    sv_contig_alignments_modifier::{clipAlignmentInterval, AlnModType},
    sv_fine_tuned_alignments::{
        AssemblyContigWithFineTunedAlignments as Tig, NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary as Dict, variant::variantcontext::VariantContext,
};
use std::collections::HashMap;
pub const MIN_READ_SPAN_AFTER_DEOVERLAP: i32 = 2;
fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub fn yieldOverlapToAlignmentTwo(
    one: &Aln,
    two: &Aln,
    dictionary: Option<&Dict>,
) -> HtsResult<bool> {
    if one.containsOnRead(two) || two.containsOnRead(one) {
        return Err(invalid(format!("assumption that two alignments don't contain one another on their read span is violated.\n{}\n{}",one.toPackedString(),two.toPackedString())));
    }
    let (a, b) = (&one.referenceSpan, &two.referenceSpan);
    if a.getContig() == b.getContig() {
        if one.forwardStrand == two.forwardStrand {
            return Ok(one.forwardStrand);
        }
        return Ok((a.getEnd() <= b.getStart()) == one.forwardStrand);
    }
    let d=dictionary.ok_or_else(||invalid(format!("despite input alignments mapped to different chromosomes, input reference sequence dictionary is null. {}\t{}",one.toPackedString(),two.toPackedString())))?;
    let (i, j) = (
        d.getSequenceIndex(a.getContig()),
        d.getSequenceIndex(b.getContig()),
    );
    if i < 0 || j < 0 {
        return Err(invalid(
            "Can't do comparison because Locatables' contigs not found in sequence dictionary",
        ));
    }
    Ok(i > j)
}

pub fn removeOverlap(
    one: &Aln,
    two: &Aln,
    overlap: i32,
    dictionary: Option<&Dict>,
    firstIsHead: bool,
    secondIsTail: bool,
) -> HtsResult<(Aln, Aln)> {
    if overlap <= 0 {
        return Err(invalid(format!(
            "Overlap on read is non-positive for two alignments: {}\t{}",
            one.toPackedString(),
            two.toPackedString()
        )));
    }
    if one.containsOnRead(two) || two.containsOnRead(one) {
        return Err(invalid(format!(
            "Two input alignments' overlap on read consumes completely one of them.\t{}\t{}",
            one.toPackedString(),
            two.toPackedString()
        )));
    }
    // The first flank has priority even if the pair also includes the last flank.
    let trimFirst =
        !firstIsHead && (secondIsTail || yieldOverlapToAlignmentTwo(one, two, dictionary)?);
    if trimFirst {
        Ok((clipAlignmentInterval(one, overlap, true)?, two.clone()))
    } else {
        Ok((one.clone(), clipAlignmentInterval(two, overlap, false)?))
    }
}
pub fn deOverlapAlignments(original: &[Aln], dictionary: Option<&Dict>) -> HtsResult<Vec<Aln>> {
    let Some(first) = original.first() else {
        return Err(Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        ));
    };
    let mut result = Vec::with_capacity(original.len());
    let mut one = first.clone();
    for two in &original[1..] {
        if two.alnModType == AlnModType::FROM_SPLIT_GAPPED_ALIGNMENT && one.containsOnRead(two) {
            continue;
        }
        let overlap = Aln::overlapOnContig(&one, two);
        let (left, right) = if overlap == 0 {
            (one, two.clone())
        } else {
            removeOverlap(
                &one,
                two,
                overlap,
                dictionary,
                &one == first,
                two == &original[original.len() - 1],
            )?
        };
        if left.getSizeOnRead() >= MIN_READ_SPAN_AFTER_DEOVERLAP {
            result.push(left);
        }
        one = right;
    }
    result.push(one);
    if Aln::overlapOnContig(&result[0], &result[result.len() - 1]) > 0 {
        let packed = original.iter().map(Aln::toPackedString).collect::<Vec<_>>();
        return Err(unhandled(format!("After alignment preprocessing, head and tail alignments should not overlap on read; otherwise it would mean some middle alignments are contained in head/tail which should not happen.{}",list(&packed))));
    }
    Ok(result)
}
pub fn furtherPreprocess(tig: &Tig, dictionary: &Dict) -> HtsResult<Tig> {
    let alignments = deOverlapAlignments(tig.getAlignments(), Some(dictionary))?;
    let contig = AlignedContig::new(
        tig.getContigName().into(),
        tig.getContigSequence().to_vec(),
        Some(alignments),
    )?;
    Ok(Tig::withMappings(
        contig,
        tig.getInsertionMappings().to_vec(),
        tig.hasEquallyGoodAlnConfigurations(),
        tig.getSAtagForGoodMappingToNonCanonicalChromosome().into(),
    ))
}
pub fn getOneVariantFromOneContig(tig: &Tig, dictionary: &Dict) -> HtsResult<(Canon, Event)> {
    let event = Event::new(furtherPreprocess(tig, dictionary)?, dictionary)?;
    Ok((Canon::new(&event)?, event))
}

fn anchor(c: &Canon) -> HtsResult<SimpleInterval> {
    let r = c.getAffectedRefRegion();
    interval(r.getContig(), r.getStart(), r.getStart())
}
pub fn toVariantContext(
    c: &Canon,
    evidence: &[Event],
    reference: impl BasicReference,
) -> HtsResult<VariantContext> {
    let pos = anchor(c)?;
    let bases = reference.getBases(&pos)?;
    annotate(c, evidence, bases.as_ref())
}

fn annotate(c: &Canon, evidence: &[Event], bases: &[u8]) -> HtsResult<VariantContext> {
    let mut b = c.toVariantContext(bases)?;
    let mut ordered = evidence
        .iter()
        .map(Event::getPreprocessedTig)
        .collect::<Vec<_>>();
    if ordered.iter().any(|tig| tig.getAlignments().is_empty()) {
        let names = ordered
            .iter()
            .map(|tig| tig.getContigName())
            .collect::<Vec<_>>();
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Some contigs were unmapped, yet seem to be used for inference.\n{c}{}",list(&names))));
    }
    ordered.sort_by(|a, b| {
        a.getContigName()
            .encode_utf16()
            .cmp(b.getContigName().encode_utf16())
    });
    let mut names = Vec::new();
    let mut mappings = Vec::new();
    let mut qualities = Vec::new();
    let mut lengths = Vec::new();
    let mut highQuality = 0;
    let mut maxLength = None;
    for tig in ordered {
        names.push(tig.getContigName());
        let sa = tig.getSAtagForGoodMappingToNonCanonicalChromosome();
        mappings.push(if sa == NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME {
            "."
        } else {
            sa
        });
        let (a, z) = (tig.getHeadAlignment()?, tig.getTailAlignment()?);
        let quality = a.mapQual.min(z.mapQual);
        let length = a.getSizeOnRead().min(z.getSizeOnRead());
        if quality >= Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD {
            highQuality += 1;
        }
        maxLength = Some(length.max(maxLength.unwrap_or(length)));
        qualities.push(quality.to_string());
        lengths.push(length.to_string());
    }
    b.attribute(V::TOTAL_MAPPINGS, names.len().to_string())
        .attribute(V::CONTIG_NAMES, names.join(","))
        .attribute(V::HQ_MAPPINGS, highQuality.to_string())
        .attribute(V::MAPPING_QUALITIES, qualities.join(","))
        .attribute(V::ALIGN_LENGTHS, lengths.join(","))
        .attribute(V::MAX_ALIGN_LENGTH, maxLength.unwrap_or(0).to_string());
    if mappings.iter().any(|s| *s != ".") {
        b.attribute(V::CTG_GOOD_NONCANONICAL_MAPPING, mappings.join(","));
    }
    b.make()
        .map_err(|e| Failure(3, format!("{}: {}", e.className(), e)))
}

/// Compute the grouped result for a collection of contigs. Preserve first
/// observation order across keys. A distributed driver owns partition routing.
pub fn makeInterpretation<'a>(
    contigs: impl IntoIterator<Item = &'a Tig>,
    dictionary: &Dict,
    mut getBases: impl FnMut(&SimpleInterval) -> HtsResult<Vec<u8>>,
) -> HtsResult<Vec<VariantContext>> {
    let mut groups: HashMap<Canon, (usize, Vec<Event>)> = HashMap::new();
    for tig in contigs {
        let (c, event) = getOneVariantFromOneContig(tig, dictionary)?;
        let index = groups.len();
        groups
            .entry(c)
            .or_insert_with(|| (index, Vec::new()))
            .1
            .push(event);
    }
    let mut ordered = groups.into_iter().collect::<Vec<_>>();
    ordered.sort_unstable_by_key(|(_, v)| v.0);
    ordered
        .into_iter()
        .map(|(c, (_, events))| {
            let bases = getBases(&anchor(&c)?)?;
            annotate(&c, &events, &bases)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::{
        samtools::SAMSequenceRecord, variant::variantcontext::VariantAttribute,
    };
    fn dict() -> Dict {
        let mut d = Dict::new();
        for s in ["chr2", "chr1"] {
            d.addSequence(SAMSequenceRecord::new(s, 8000).unwrap())
                .unwrap();
        }
        d
    }
    fn aln(s: &str) -> Aln {
        Aln::fromSATag(s).unwrap()
    }
    #[test]
    fn clip_at_insertion_and_deletion_updates_both_spans() {
        let a = aln("chr1,101,+,3S4M2I7M5S,60,0,10");
        let b = clipAlignmentInterval(&a, 4, false).unwrap();
        assert_eq!(b.toPackedString(), "10_16_chr1:105-111_+_9S7M5S_60_-1_-1_H");
        let a = aln("chr1,101,+,3S4M2D7M5S,60,0,10");
        let b = clipAlignmentInterval(&a, 7, true).unwrap();
        assert_eq!(b.toPackedString(), "4_7_chr1:101-104_+_3S4M12S_60_-1_-1_H");
        assert!(clipAlignmentInterval(&a, 11, false).is_err());
        assert!(clipAlignmentInterval(&a, -1, true).is_err());
    }
    #[test]
    fn flanks_take_priority_over_dictionary_ties() {
        let a = aln("chr1,101,+,10M8S,60,0,10");
        let b = aln("chr2,201,+,8S10M,40,0,10");
        assert!(yieldOverlapToAlignmentTwo(&a, &b, Some(&dict())).unwrap());
        assert!(yieldOverlapToAlignmentTwo(&a, &b, None).is_err());
        let (x, y) = removeOverlap(&a, &b, 2, None, true, true).unwrap();
        assert_eq!(x, a);
        assert_eq!(y.startInAssembledContig, 11);
        let (x, y) = removeOverlap(&a, &b, 2, None, false, true).unwrap();
        assert_eq!(y, b);
        assert_eq!(x.endInAssembledContig, 8);
        assert!(removeOverlap(&a, &b, 0, None, true, true).is_err());
    }
    #[test]
    fn contained_split_is_dropped_ordinary_containment_fails() {
        let a = aln("chr1,101,+,10M10S,60,0,10");
        let mut b = aln("chr2,201,+,5S3M12S,40,0,10");
        let c = aln("chr1,150,+,10S10M,60,0,10");
        assert!(deOverlapAlignments(&[a.clone(), b.clone(), c.clone()], None).is_err());
        b.alnModType = AlnModType::FROM_SPLIT_GAPPED_ALIGNMENT;
        let prepared = deOverlapAlignments(&[a.clone(), b, c.clone()], None).unwrap();
        assert_eq!(prepared, vec![a, c]);
    }
    #[test]
    fn shared_evidence_is_sorted_and_fetches_one_anchor_per_group() {
        let make = |name: &str, mq: i32, tag: &str, base: u8| {
            let x = vec![
                aln(&format!("chr1,100,+,10M20S,{mq},0,10")),
                aln("chr2,300,+,10S10M10S,60,0,10"),
                aln("chr1,110,+,20S10M,60,0,10"),
            ];
            Tig::withMappings(
                AlignedContig::new(name.into(), vec![base; 30], Some(x)).unwrap(),
                vec![],
                false,
                tag.into(),
            )
        };
        let ti = [
            make("z", 60, "NONE", b'A'),
            make("a", 30, "alternate", b'A'),
            make("m", 60, "NONE", b'T'),
        ];
        let mut calls = 0;
        let rows = makeInterpretation(&ti, &dict(), |pos| {
            calls += 1;
            assert_eq!(pos.to_string(), "chr1:109-109");
            Ok(vec![b'A'])
        })
        .unwrap();
        assert_eq!((rows.len(), calls), (2, 2));
        for (k, v) in [
            (V::CONTIG_NAMES, "a,z"),
            (V::TOTAL_MAPPINGS, "2"),
            (V::MAPPING_QUALITIES, "30,60"),
            (V::HQ_MAPPINGS, "1"),
            (V::ALIGN_LENGTHS, "10,10"),
            (V::MAX_ALIGN_LENGTH, "10"),
            (V::CTG_GOOD_NONCANONICAL_MAPPING, "alternate,."),
        ] {
            assert_eq!(
                rows[0].getAttribute(k),
                Some(&VariantAttribute::String(v.into()))
            );
        }
        assert!(!rows[1].hasAttribute(V::CTG_GOOD_NONCANONICAL_MAPPING));
    }
}
