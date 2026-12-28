//! Interpret overlapping alignments as complex structural variants.
//! Input intervals run in the original contig direction on either strand.
#![allow(non_snake_case)]
use crate::{
    basic_reference::BasicReference,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{
        ALIGN_LENGTHS, CONTIG_NAMES, CTG_GOOD_NONCANONICAL_MAPPING, HQ_MAPPINGS, MAPPING_QUALITIES,
        MAX_ALIGN_LENGTH, TOTAL_MAPPINGS,
    },
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_contig_alignments_modifier::{clipAlignmentInterval, AlnModType},
    sv_cpx_variant_canonical_representation::CpxVariantCanonicalRepresentation as Interpretation,
    sv_cpx_variant_inducing_assembly_contig::{
        interval, CpxVariantInducingAssemblyContig as Evidence,
    },
    sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use std::borrow::Cow;

pub const MIN_READ_SPAN_AFTER_DEOVERLAP: i32 = 2;

fn invalid(reason: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {reason}"))
}

pub fn furtherPreprocess(
    contig: &AssemblyContigWithFineTunedAlignments,
    dictionary: Option<&SAMSequenceDictionary>,
) -> HtsResult<AssemblyContigWithFineTunedAlignments> {
    let intervals = deOverlapAlignments(contig.getAlignments(), dictionary)?;
    let source = AlignedContig::new(
        contig.getContigName().to_owned(),
        contig.getContigSequence().to_vec(),
        Some(intervals),
    )?;
    Ok(AssemblyContigWithFineTunedAlignments::withSATag(
        source,
        contig.getInsertionMappings().to_vec(),
        contig.hasEquallyGoodAlnConfigurations(),
        contig
            .getSAtagForGoodMappingToNonCanonicalChromosome()
            .to_owned(),
    ))
}

pub fn deOverlapAlignments(
    original: &[AlignmentInterval],
    dictionary: Option<&SAMSequenceDictionary>,
) -> HtsResult<Vec<AlignmentInterval>> {
    let (head, rest) = original.split_first().ok_or_else(|| {
        Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        )
    })?;
    let tail = original.last().expect("nonempty input");
    let mut result = Vec::with_capacity(original.len());
    let mut one = Cow::Borrowed(head);
    for two in rest {
        if two.alnModType == AlnModType::FROM_SPLIT_GAPPED_ALIGNMENT && one.containsOnRead(two) {
            continue;
        }
        let overlap = AlignmentInterval::overlapOnContig(&one, two);
        let (left, right) = if overlap == 0 {
            (one, Cow::Borrowed(two))
        } else {
            // The original compares interval values after the previous clip,
            // including modification type. Index checks would change ties.
            let atHead = one.as_ref() == head;
            removeOverlapPending(one, two, overlap, dictionary, atHead, two == tail)?
        };
        if left.getSizeOnRead() >= MIN_READ_SPAN_AFTER_DEOVERLAP {
            result.push(left.into_owned());
        }
        one = right;
    }
    // The final block is retained unconditionally. A one-element result also
    // passes through the head/tail overlap check.
    result.push(one.into_owned());
    if AlignmentInterval::overlapOnContig(&result[0], &result[result.len() - 1]) > 0 {
        let intervals = original
            .iter()
            .map(AlignmentInterval::toPackedString)
            .collect::<Vec<_>>()
            .join(", ");
        return Err(unhandledCaseSeen(format!(
            "After alignment preprocessing, head and tail alignments should not overlap on read; otherwise it would mean some middle alignments are contained in head/tail which should not happen.[{intervals}]"
        )));
    }
    Ok(result)
}

pub fn removeOverlap(
    one: &AlignmentInterval,
    two: &AlignmentInterval,
    overlapOnRead: i32,
    dictionary: Option<&SAMSequenceDictionary>,
    firstIsAlignmentHead: bool,
    secondIsAlignmentTail: bool,
) -> HtsResult<(AlignmentInterval, AlignmentInterval)> {
    let (left, right) = removeOverlapPending(
        Cow::Borrowed(one),
        two,
        overlapOnRead,
        dictionary,
        firstIsAlignmentHead,
        secondIsAlignmentTail,
    )?;
    Ok((left.into_owned(), right.into_owned()))
}

// Reuse an alignment produced in the preceding iteration. Only clone a
// borrowed source when a surviving interval is committed to the output.
fn removeOverlapPending<'a>(
    one: Cow<'a, AlignmentInterval>,
    two: &'a AlignmentInterval,
    overlapOnRead: i32,
    dictionary: Option<&SAMSequenceDictionary>,
    firstIsAlignmentHead: bool,
    secondIsAlignmentTail: bool,
) -> HtsResult<(Cow<'a, AlignmentInterval>, Cow<'a, AlignmentInterval>)> {
    if overlapOnRead <= 0 {
        return Err(invalid(format!(
            "Overlap on read is non-positive for two alignments: {}\t{}",
            one.toPackedString(),
            two.toPackedString()
        )));
    }
    if one.containsOnRead(two) || two.containsOnRead(&one) {
        return Err(invalid(format!(
            "Two input alignments' overlap on read consumes completely one of them.\t{}\t{}",
            one.toPackedString(),
            two.toPackedString()
        )));
    }
    if !firstIsAlignmentHead
        && (secondIsAlignmentTail || yieldOverlapToAlignmentTwo(&one, two, dictionary)?)
    {
        Ok((
            Cow::Owned(clipAlignmentInterval(&one, overlapOnRead, true)?),
            Cow::Borrowed(two),
        ))
    } else {
        Ok((
            one,
            Cow::Owned(clipAlignmentInterval(two, overlapOnRead, false)?),
        ))
    }
}

pub fn yieldOverlapToAlignmentTwo(
    one: &AlignmentInterval,
    two: &AlignmentInterval,
    dictionary: Option<&SAMSequenceDictionary>,
) -> HtsResult<bool> {
    if one.containsOnRead(two) || two.containsOnRead(one) {
        return Err(invalid(format!(
            "assumption that two alignments don't contain one another on their read span is violated.\n{}\n{}",
            one.toPackedString(), two.toPackedString()
        )));
    }
    let first = &one.referenceSpan;
    let second = &two.referenceSpan;
    if first.getContig() == second.getContig() {
        return Ok(if one.forwardStrand == two.forwardStrand {
            one.forwardStrand
        } else {
            (first.getEnd() <= second.getStart()) == one.forwardStrand
        });
    }
    let dictionary = dictionary.ok_or_else(|| invalid(format!(
        "despite input alignments mapped to different chromosomes, input reference sequence dictionary is null. {}\t{}",
        one.toPackedString(), two.toPackedString()
    )))?;
    let a = dictionary.getSequenceIndex(first.getContig());
    let b = dictionary.getSequenceIndex(second.getContig());
    if a == -1 || b == -1 {
        return Err(invalid(
            "Can't do comparison because Locatables' contigs not found in sequence dictionary",
        ));
    }
    Ok(a > b)
}

pub(crate) fn unhandledCaseSeen(message: String) -> Failure {
    Failure(3,format!("org.broadinstitute.hellbender.tools.spark.sv.discovery.inference.CpxVariantInterpreter$UnhandledCaseSeen: {message}"))
}

pub fn getOneVariantFromOneContig(
    contig: &AssemblyContigWithFineTunedAlignments,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<(Interpretation, Evidence)> {
    let processed = furtherPreprocess(contig, Some(dictionary))?;
    let evidence = Evidence::new(processed, dictionary)?;
    Ok((Interpretation::new(&evidence)?, evidence))
}

/// Local equivalent of grouping the (interpretation, evidence) pairs by key.
/// Output groups follow input encounter order. Spark's physical partition
/// order is not part of the event definition.
pub fn makeInterpretation(
    contigs: &[AssemblyContigWithFineTunedAlignments],
    dictionary: &SAMSequenceDictionary,
    reference: &impl crate::reference_spark_source::ReferenceSparkSource,
) -> HtsResult<Vec<VariantContext>> {
    makeInterpretationInPartitions(contigs, dictionary, reference, None)
}

pub(crate) fn makeInterpretationInPartitions(
    contigs: &[AssemblyContigWithFineTunedAlignments],
    dictionary: &SAMSequenceDictionary,
    reference: &impl crate::reference_spark_source::ReferenceSparkSource,
    partitions: Option<std::num::NonZeroUsize>,
) -> HtsResult<Vec<VariantContext>> {
    use std::collections::{hash_map::Entry, HashMap};
    let mut groups = HashMap::new();
    for contig in contigs {
        let (key, evidence) = getOneVariantFromOneContig(contig, dictionary)?;
        let idx = groups.len();
        match groups.entry(key) {
            Entry::Vacant(v) => {
                v.insert((idx, vec![evidence]));
            }
            Entry::Occupied(mut v) => v.get_mut().1.push(evidence),
        }
    }
    let mut ordered: Vec<_> = groups.into_iter().collect();
    ordered.sort_unstable_by_key(|(_, (i, _))| *i);
    if let Some(count) = partitions {
        ordered = crate::spark_sharder::collectGrouped(ordered, count, |(key, _)| key.hashCode());
    }
    ordered
        .into_iter()
        .map(|(key, (_, support))| toVariantContext(&key, &support, reference))
        .collect()
}

pub fn toVariantContext(
    interpretation: &Interpretation,
    evidence: &[Evidence],
    reference: impl BasicReference,
) -> HtsResult<VariantContext> {
    let region = interpretation.getAffectedRefRegion();
    let locus = interval(region.getContig(), region.getStart(), region.getStart())?;
    let bases = reference.getBases(&locus)?;
    let mut builder = interpretation.toVariantContext(bases.as_ref())?;
    let mut contigs: Vec<_> = evidence.iter().map(Evidence::getPreprocessedTig).collect();
    if contigs.iter().any(|t| t.getAlignments().is_empty()) {
        let names = contigs
            .iter()
            .map(|t| t.getContigName())
            .collect::<Vec<_>>()
            .join(", ");
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Some contigs were unmapped, yet seem to be used for inference.\n{}[{names}]",interpretation.toString())));
    }
    contigs.sort_by(|a, b| {
        a.getContigName()
            .encode_utf16()
            .cmp(b.getContigName().encode_utf16())
    });
    let mut names = Vec::with_capacity(contigs.len());
    let mut tags = Vec::with_capacity(contigs.len());
    let mut qualities = Vec::with_capacity(contigs.len());
    let mut lengths = Vec::with_capacity(contigs.len());
    let mut highQuality = 0;
    let mut maxLength: Option<i32> = None;
    for tig in contigs {
        names.push(tig.getContigName());
        let tag = tig.getSAtagForGoodMappingToNonCanonicalChromosome();
        tags.push(if tag == NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME {
            "."
        } else {
            tag
        });
        let head = tig.getHeadAlignment()?;
        let tail = tig.getTailAlignment()?;
        let mq = head.mapQual.min(tail.mapQual);
        let len = head.getSizeOnRead().min(tail.getSizeOnRead());
        if mq >= Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD {
            highQuality += 1;
        }
        maxLength = Some(maxLength.map_or(len, |m| m.max(len)));
        qualities.push(mq.to_string());
        lengths.push(len.to_string());
    }
    builder
        .attribute(TOTAL_MAPPINGS, names.len().to_string())
        .attribute(CONTIG_NAMES, names.join(","));
    if tags.iter().any(|t| *t != ".") {
        builder.attribute(CTG_GOOD_NONCANONICAL_MAPPING, tags.join(","));
    }
    builder
        .attribute(HQ_MAPPINGS, highQuality.to_string())
        .attribute(MAPPING_QUALITIES, qualities.join(","))
        .attribute(ALIGN_LENGTHS, lengths.join(","))
        .attribute(MAX_ALIGN_LENGTH, maxLength.unwrap_or(0).to_string());
    builder.makeOwned().map_err(|e| Failure(3, e.to_string()))
}
