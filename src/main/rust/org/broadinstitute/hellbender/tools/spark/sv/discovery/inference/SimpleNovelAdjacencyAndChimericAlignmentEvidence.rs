//! VCF INFO fields derived from the supporting alignment pairs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants as C,
    simple_sv_type::SimpleSVType,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_alignment_interval::AlignmentInterval,
    sv_fine_tuned_alignments::NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME,
    sv_interval::SVInterval,
    sv_interval_tree::LabeledSVIntervalTree,
    sv_novel_adjacency::{NovelAdjacencyAndAltHaplotype, ResolvedVariant},
    sv_simple_chimera::SimpleChimera,
};
use ruhtsjdk::htsjdk::{
    samtools::{util::StringUtil, SAMSequenceDictionary},
    variant::variantcontext::{VariantAttribute as Value, VariantContext, VariantContextBuilder},
};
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
            minAL: a
                .referenceSpan
                .size()
                .min(b.referenceSpan.size())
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
    let mut annotations = splitAlignmentEvidence
        .iter()
        .map(ChimericContigAlignmentEvidenceAnnotations::new)
        .collect::<Vec<_>>();
    annotations.sort_by(|a, b| {
        a.sourceContigName
            .encode_utf16()
            .cmp(b.sourceContigName.encode_utf16())
    });
    let mut attrs = BTreeMap::new();
    attrs.insert(C::TOTAL_MAPPINGS, Value::Integer(annotations.len() as i32));
    attrs.insert(
        C::HQ_MAPPINGS,
        Value::Long(
            annotations
                .iter()
                .filter(|item| item.minMQ == Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD)
                .count() as i64,
        ),
    );
    attrs.insert(
        C::MAPPING_QUALITIES,
        Value::String(
            annotations
                .iter()
                .map(|item| item.minMQ.to_string())
                .collect::<Vec<_>>()
                .join(","),
        ),
    );
    attrs.insert(
        C::ALIGN_LENGTHS,
        Value::String(
            annotations
                .iter()
                .map(|item| item.minAL.to_string())
                .collect::<Vec<_>>()
                .join(","),
        ),
    );
    attrs.insert(
        C::MAX_ALIGN_LENGTH,
        Value::Integer(annotations.iter().map(|item| item.minAL).max().unwrap_or(0)),
    );
    attrs.insert(
        C::CONTIG_NAMES,
        Value::String(
            annotations
                .iter()
                .map(|item| item.sourceContigName)
                .collect::<Vec<_>>()
                .join(","),
        ),
    );
    let mut mappings = annotations
        .iter()
        .flat_map(|item| item.insSeqMappings)
        .map(String::as_str)
        .collect::<Vec<_>>();
    if !mappings.is_empty() {
        mappings.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        attrs.insert(
            C::INSERTED_SEQUENCE_MAPPINGS,
            Value::String(mappings.join(",")),
        );
    }
    let tags = annotations
        .iter()
        .map(|item| item.goodNonCanonicalMappingSATag)
        .filter(|&tag| tag != NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME)
        .collect::<Vec<_>>();
    if !tags.is_empty() {
        attrs.insert(
            C::CTG_GOOD_NONCANONICAL_MAPPING,
            Value::String(tags.join(",")),
        );
    }
    attrs
}

pub struct SimpleNovelAdjacencyAndChimericAlignmentEvidence {
    novelAdjacencyAndAltHaplotype: NovelAdjacencyAndAltHaplotype,
    alignmentEvidence: Vec<SimpleChimera>,
}

fn failure(error: impl std::fmt::Display) -> Failure {
    Failure(3, error.to_string())
}

impl SimpleNovelAdjacencyAndChimericAlignmentEvidence {
    pub fn new(
        novelAdjacencyReferenceLocations: NovelAdjacencyAndAltHaplotype,
        alignmentEvidence: Vec<SimpleChimera>,
    ) -> Self {
        Self {
            novelAdjacencyAndAltHaplotype: novelAdjacencyReferenceLocations,
            alignmentEvidence,
        }
    }

    pub fn getNovelAdjacencyReferenceLocations(&self) -> &NovelAdjacencyAndAltHaplotype {
        &self.novelAdjacencyAndAltHaplotype
    }

    pub fn getAltHaplotypeSequence(&self) -> &[u8] {
        self.novelAdjacencyAndAltHaplotype.getAltHaplotypeSequence()
    }

    pub fn getAlignmentEvidence(&self) -> &[SimpleChimera] {
        &self.alignmentEvidence
    }

    pub fn toVariantContexts(
        &self,
        svTypes: &[ResolvedVariant],
        sampleId: Option<&str>,
        refDict: &SAMSequenceDictionary,
        cnvCalls: Option<&LabeledSVIntervalTree<VariantContext>>,
    ) -> HtsResult<Vec<VariantContext>> {
        match svTypes {
            [single] => Ok(vec![self
                .produceAnnotatedVcFromAssemblyEvidence(single, refDict, cnvCalls, sampleId)?
                .makeOwned()
                .map_err(failure)?]),
            [first, second] => {
                let linkKey = if matches!(first, ResolvedVariant::BreakEnd(_)) {
                    C::BND_MATEID_STR
                } else {
                    C::LINK
                };
                self.produceLinkedAssemblyBasedVariants(
                    first, second, refDict, cnvCalls, sampleId, linkKey,
                )
            }
            _ => {
                let types = svTypes
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ");
                Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: Wrong number of variants sent for analysis: [{types}]\nWe currently only support 1 (symbolic simple or CPX) or 2 (BND mate pairs) variants for producing annotated variants.")))
            }
        }
    }

    pub fn produceAnnotatedVcFromAssemblyEvidence(
        &self,
        inferredType: &ResolvedVariant,
        sequenceDictionary: &SAMSequenceDictionary,
        cnvCalls: Option<&LabeledSVIntervalTree<VariantContext>>,
        sampleId: Option<&str>,
    ) -> HtsResult<VariantContextBuilder> {
        let mut builder = inferredType.getBasicInformation();
        for (key, value) in self
            .novelAdjacencyAndAltHaplotype
            .getComplication()
            .toVariantAttributes()
        {
            builder.attribute(key, value);
        }
        for (key, value) in getAssemblyEvidenceRelatedAnnotations(&self.alignmentEvidence) {
            builder.attribute(key, value);
        }
        if !matches!(inferredType, ResolvedVariant::BreakEnd(_)) {
            let bases = self.getAltHaplotypeSequence();
            if !bases.is_empty() {
                builder.attribute(C::SEQ_ALT_HAPLOTYPE, StringUtil::bytesToString(bases));
            }
        }
        annotateWithExternalCNVCalls(
            inferredType,
            builder,
            sequenceDictionary,
            cnvCalls,
            sampleId,
        )
    }

    pub fn produceLinkedAssemblyBasedVariants(
        &self,
        svType1: &ResolvedVariant,
        svType2: &ResolvedVariant,
        sequenceDictionary: &SAMSequenceDictionary,
        cnvCalls: Option<&LabeledSVIntervalTree<VariantContext>>,
        sampleId: Option<&str>,
        linkKey: &str,
    ) -> HtsResult<Vec<VariantContext>> {
        let build = |ty| {
            self.produceAnnotatedVcFromAssemblyEvidence(ty, sequenceDictionary, cnvCalls, sampleId)?
                .makeOwned()
                .map_err(failure)
        };
        let first = build(svType1)?;
        let second = build(svType2)?;
        let mut left = VariantContextBuilder::fromVariant(&first);
        let mut right = VariantContextBuilder::fromVariant(&second);
        left.attribute(linkKey, second.getID());
        right.attribute(linkKey, first.getID());
        // In a replacement decomposed into DEL and INS, only INS retains
        // information about the inserted sequence.
        let deletion =
            |ty: &ResolvedVariant| matches!(ty, ResolvedVariant::Simple(SimpleSVType::Deletion(_)));
        if let Some(builder) = if deletion(svType1) {
            Some(&mut left)
        } else if deletion(svType2) {
            Some(&mut right)
        } else {
            None
        } {
            builder
                .rmAttribute(C::INSERTED_SEQUENCE)
                .rmAttribute(C::INSERTED_SEQUENCE_LENGTH)
                .rmAttribute(C::SEQ_ALT_HAPLOTYPE);
        }
        Ok(vec![
            left.makeOwned().map_err(failure)?,
            right.makeOwned().map_err(failure)?,
        ])
    }
}

fn annotateWithExternalCNVCalls(
    record: &ResolvedVariant,
    mut inputBuilder: VariantContextBuilder,
    sequenceDictionary: &SAMSequenceDictionary,
    cnvCalls: Option<&LabeledSVIntervalTree<VariantContext>>,
    sampleId: Option<&str>,
) -> HtsResult<VariantContextBuilder> {
    let Some(calls) = cnvCalls else {
        return Ok(inputBuilder);
    };
    let interval = SVInterval::new(
        sequenceDictionary.getSequenceIndex(record.getVariantChromosome()),
        record.getVariantStart(),
        record.getVariantStop(),
    )?;
    let mut annotation = String::new();
    for (_, variant) in calls.overlappers(interval) {
        if !annotation.is_empty() {
            annotation.push(',');
        }
        annotation.push_str(&formatExternalCNVCallAnnotation(variant, sampleId)?);
    }
    if !annotation.is_empty() {
        inputBuilder.attribute(C::EXTERNAL_CNV_CALLS, annotation);
    }
    Ok(inputBuilder)
}

fn formatExternalCNVCallAnnotation(
    externalCNVCall: &VariantContext,
    sampleId: Option<&str>,
) -> HtsResult<String> {
    let genotype = externalCNVCall.getGenotype(sampleId).map_err(failure)?.ok_or_else(||Failure(3,
        "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotype(String)\" is null".into()
    ))?;
    let field = |key| {
        genotype.withExtendedAttribute(key, |value| value.unwrap_or(&Value::Null).to_string())
    };
    Ok(format!(
        "{}:{}:{}",
        externalCNVCall.getID(),
        field(C::COPY_NUMBER_FORMAT),
        field(C::COPY_NUMBER_QUALITY_FORMAT)
    ))
}
