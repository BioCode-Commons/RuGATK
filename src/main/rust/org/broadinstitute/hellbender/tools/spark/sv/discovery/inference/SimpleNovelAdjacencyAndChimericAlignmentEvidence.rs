//! VCF INFO fields derived from the supporting alignment pairs.
#![allow(non_snake_case)]
use crate::{
    gatksv_vcf_constants as C,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute as Value;
use std::collections::BTreeMap;

struct ChimericContigAlignmentEvidenceAnnotations<'a> {
    minMQ: i32,
    minAL: i32,
    sourceContigName: &'a str,
    insSeqMappings: &'a [String],
    goodNonCanonicalMappingSATag: &'a str,
}

impl<'a> ChimericContigAlignmentEvidenceAnnotations<'a> {
    fn new(simpleChimera: &'a SimpleChimera) -> Self {
        let a = &simpleChimera.regionWithLowerCoordOnContig;
        let b = &simpleChimera.regionWithHigherCoordOnContig;
        Self {
            minMQ: a.mapQual.min(b.mapQual),
            minAL: a.referenceSpan.size().min(b.referenceSpan.size())
                .wrapping_sub(AlignmentInterval::overlapOnContig(a, b)),
            sourceContigName: &simpleChimera.sourceContigName,
            insSeqMappings: &simpleChimera.insertionMappings,
            goodNonCanonicalMappingSATag: &simpleChimera.goodNonCanonicalMappingSATag,
        }
    }
}

pub fn getAssemblyEvidenceRelatedAnnotations(
    splitAlignmentEvidence: &[SimpleChimera],
) -> BTreeMap<&'static str, Value> {
    let mut annotations = splitAlignmentEvidence.iter()
        .map(ChimericContigAlignmentEvidenceAnnotations::new).collect::<Vec<_>>();
    annotations.sort_by(|a, b| a.sourceContigName.encode_utf16().cmp(b.sourceContigName.encode_utf16()));
    let mut attrs = BTreeMap::new();
    attrs.insert(C::TOTAL_MAPPINGS, Value::Integer(annotations.len() as i32));
    attrs.insert(C::HQ_MAPPINGS, Value::Long(annotations.iter()
        .filter(|item| item.minMQ == Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD).count() as i64));
    attrs.insert(C::MAPPING_QUALITIES, Value::String(annotations.iter()
        .map(|item| item.minMQ.to_string()).collect::<Vec<_>>().join(",")));
    attrs.insert(C::ALIGN_LENGTHS, Value::String(annotations.iter()
        .map(|item| item.minAL.to_string()).collect::<Vec<_>>().join(",")));
    attrs.insert(C::MAX_ALIGN_LENGTH, Value::Integer(annotations.iter()
        .map(|item| item.minAL).max().unwrap_or(0)));
    attrs.insert(C::CONTIG_NAMES, Value::String(annotations.iter()
        .map(|item| item.sourceContigName).collect::<Vec<_>>().join(",")));
    let mut mappings = annotations.iter().flat_map(|item| item.insSeqMappings).map(String::as_str)
        .collect::<Vec<_>>();
    if !mappings.is_empty() {
        mappings.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        attrs.insert(C::INSERTED_SEQUENCE_MAPPINGS, Value::String(mappings.join(",")));
    }
    let tags = annotations.iter().map(|item| item.goodNonCanonicalMappingSATag)
        .filter(|&tag| tag != NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME).collect::<Vec<_>>();
    if !tags.is_empty() {
        attrs.insert(C::CTG_GOOD_NONCANONICAL_MAPPING, Value::String(tags.join(",")));
    }
    attrs
}
