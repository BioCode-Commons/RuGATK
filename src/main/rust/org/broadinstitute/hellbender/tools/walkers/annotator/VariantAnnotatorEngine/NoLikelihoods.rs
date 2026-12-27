//! Joint callers pass null read likelihoods. This differs from the empty
//! likelihood matrix constructed by a readless VariantAnnotator traversal.
use super::{
    allele_fraction::AlleleFraction, allele_pseudo_depth::AllelePseudoDepth,
    genotype_annotation::{annotateGenotypesWith, GenotypeAnnotation},
    genotype_summaries::GenotypeSummaries, info_field_annotation::{Fields, InfoFieldAnnotation},
    reference_bases::ReferenceBases, sample_list::SampleList,
    internal, Builder, HtsResult, Line, ReferenceContext, VariantAnnotation, VC,
};
use crate::{
    gatk_vcf_constants::{
        BASE_QUAL_HISTOGRAM_KEY, CLIPPING_RANK_SUM_KEY, LIKELIHOOD_RANK_SUM_KEY, N_COUNT_KEY,
        AS_UNIQUE_ALT_READ_SET_COUNT_KEY, ORIGINAL_CONTIG_MISMATCH_KEY,
    },
    gatk_vcf_header_lines_native::getInfoLine,
    possible_de_novo::PossibleDeNovo,
    queryname_sam::exception,
    transmitted_singleton,
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFConstants, VCFStandardHeaderLines};

#[derive(Default, Clone, Copy)]
pub(crate) struct Selection {
    alleleFraction: bool,
    pseudoDepth: bool,
    summaries: bool,
    samples: bool,
    referenceBases: bool,
    histogram: bool,
    clippingRankSum: bool,
    likelihoodRankSum: bool,
    countNs: bool,
    mappingQualityZero: bool,
    originalAlignment: bool,
    possibleDeNovo: bool,
    transmittedSingleton: bool,
    uniqueAltReadCount: bool,
}

impl Selection {
    pub(crate) fn validateFounderArguments(self) -> bool {
        use crate::pedigree_annotation_native::PedigreeAnnotation;
        let pedigree = PedigreeAnnotation::new(None);
        if self.possibleDeNovo {
            pedigree.validateArgumentsWhenPedigreeRequired("PossibleDeNovo", true);
        }
        if self.transmittedSingleton {
            pedigree.validateArgumentsWhenPedigreeRequired("TransmittedSingleton", true);
        }
        self.possibleDeNovo || self.transmittedSingleton
    }

    pub(crate) fn select(&mut self, name: &str) -> bool {
        let field = match name {
            "AlleleFraction" => &mut self.alleleFraction,
            "AllelePseudoDepth" => &mut self.pseudoDepth,
            "GenotypeSummaries" => &mut self.summaries,
            "SampleList" => &mut self.samples,
            "ReferenceBases" => &mut self.referenceBases,
            "BaseQualityHistogram" => &mut self.histogram,
            "ClippingRankSumTest" => &mut self.clippingRankSum,
            "LikelihoodRankSumTest" => &mut self.likelihoodRankSum,
            "CountNs" => &mut self.countNs,
            "MappingQualityZero" => &mut self.mappingQualityZero,
            "OriginalAlignment" => &mut self.originalAlignment,
            "PossibleDeNovo" => &mut self.possibleDeNovo,
            "TransmittedSingleton" => &mut self.transmittedSingleton,
            "UniqueAltReadCount" => &mut self.uniqueAltReadCount,
            _ => return false,
        };
        *field = true;
        true
    }

    pub(crate) fn getDescriptions(self, lines: &mut Vec<Line>) -> HtsResult<()> {
        if self.histogram { lines.push(getInfoLine(BASE_QUAL_HISTOGRAM_KEY)?.into()); }
        if self.clippingRankSum { lines.push(getInfoLine(CLIPPING_RANK_SUM_KEY)?.into()); }
        if self.countNs { lines.push(getInfoLine(N_COUNT_KEY)?.into()); }
        if self.summaries { lines.extend(GenotypeSummaries::default().getDescriptions()?); }
        if self.likelihoodRankSum { lines.push(getInfoLine(LIKELIHOOD_RANK_SUM_KEY)?.into()); }
        if self.mappingQualityZero {
            lines.push(VCFStandardHeaderLines::getInfoLine(VCFConstants::MAPPING_QUALITY_ZERO_KEY)
                .map_err(internal)?.clone().into());
        }
        if self.originalAlignment { lines.push(getInfoLine(ORIGINAL_CONTIG_MISMATCH_KEY)?.into()); }
        if self.possibleDeNovo {
            for key in PossibleDeNovo::getKeyNames() { lines.push(getInfoLine(key)?.into()); }
        }
        if self.referenceBases { lines.extend(ReferenceBases.getDescriptions()?); }
        if self.samples { lines.extend(SampleList.getDescriptions()?); }
        if self.transmittedSingleton {
            for key in transmitted_singleton::getKeyNames() { lines.push(getInfoLine(key)?.into()); }
        }
        if self.uniqueAltReadCount { lines.push(getInfoLine(AS_UNIQUE_ALT_READ_SET_COUNT_KEY)?.into()); }
        if self.alleleFraction { lines.extend(AlleleFraction.getDescriptions()?); }
        if self.pseudoDepth { lines.extend(AllelePseudoDepth::headerLines()?); }
        Ok(())
    }
}

pub(crate) struct NoLikelihoods {
    selected: Selection,
    summaries: GenotypeSummaries,
    fields: Fields,
}

impl NoLikelihoods {
    pub(crate) fn new(selected: Selection) -> Self {
        Self { selected, summaries: GenotypeSummaries::default(), fields: Vec::new() }
    }

    pub(crate) fn annotateGenotypes(&self, vc: VC) -> HtsResult<VC> {
        if !self.selected.alleleFraction { return Ok(vc); }
        // AllelePseudoDepth immediately returns on null likelihoods.
        // AlleleFraction still uses AD, but never synthesizes missing AD.
        annotateGenotypesWith(vc, |vc, gt, gb| {
            if gt.getAD().is_some() { AlleleFraction.annotate(vc, gt, gb)?; }
            Ok(())
        })
    }

    pub(crate) fn addInfoAnnotations(
        &mut self, vc: VC, reference: &mut ReferenceContext, locus: (i32, i32),
    ) -> HtsResult<VC> {
        // Histogram, CountNs and MappingQualityZero leave the original
        // fields alone when the annotation engine supplies no likelihoods.
        // RankSumTest.annotate also has no evidence for either allele and
        // returns an empty map, even if hom-ref annotation is requested.
        if self.selected.summaries {
            self.summaries.annotate(None, &vc, &mut self.fields)?;
        }
        // OriginalAlignment checks Utils.nonNull(likelihoods) before it
        // consults TLOD. The error only occurs if annotation is attempted.
        if self.selected.originalAlignment {
            return Err(exception("java.lang.IllegalArgumentException", "Null object is not allowed here."));
        }
        // Without a pedigree, PossibleDeNovo and TransmittedSingleton have
        // no complete trios and return empty maps. A founder list alone
        // does not establish parent/child relationships.
        if self.selected.referenceBases {
            ReferenceBases::annotateInWindow(Some(reference), &vc, (locus.0 - 10).max(1),
                locus.1.saturating_add(10), &mut self.fields)?;
        }
        if self.selected.samples { SampleList.annotate(None, &vc, &mut self.fields)?; }
        if self.selected.uniqueAltReadCount {
            // UniqueAltReadCount dereferences the null likelihoods within
            // its per-ALT lambda. An empty list instead encodes as "".
            if !vc.getAlternateAlleles().is_empty() {
                return Err(exception("java.lang.NullPointerException", concat!(
                    "Cannot invoke \"org.broadinstitute.hellbender.utils.genotyper.",
                    "AlleleLikelihoods.bestAllelesBreakingTies()\" because \"likelihoods\" is null"
                )));
            }
            self.fields.push((AS_UNIQUE_ALT_READ_SET_COUNT_KEY, String::new().into()));
        }
        if self.fields.is_empty() { return Ok(vc); }
        let mut builder = Builder::fromOwnedVariant(vc);
        for (key, value) in self.fields.drain(..) { builder.attribute(key, value); }
        builder.makeOwned().map_err(internal)
    }
}
