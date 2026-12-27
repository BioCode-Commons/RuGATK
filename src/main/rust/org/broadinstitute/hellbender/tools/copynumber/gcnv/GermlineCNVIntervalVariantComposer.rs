#![allow(non_snake_case)]
use crate::{
    copy_number_posterior_distribution::CopyNumberPosteriorDistribution as Distribution,
    failure::{Failure, HtsResult},
    germline_cnv_variant_composer::{GermlineCNVVariantComposer, ALL_ALLELES, VARIANT_PREFIX},
    integer_copy_number_state::IntegerCopyNumberState as State,
    interval_copy_number_genotyping_data::IntervalCopyNumberGenotypingData as Data,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, GenotypeBuilder, GenotypesContext, VariantAttribute,
            VariantContext, VariantContextBuilder,
        },
        vcf::{
            VCFConstants, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount,
            VCFHeaderLineType as Kind, VCFInfoHeaderLine, VCFMetadataLine,
        },
    },
};
use std::{collections::HashSet, sync::Arc};

pub const CN: &str = "CN";
pub const CNLP: &str = "CNLP";
pub const CNQ: &str = "CNQ";

pub struct GermlineCNVIntervalVariantComposer<'a> {
    outputWriter: &'a mut dyn VariantContextWriter,
    sampleName: String,
    refAutosomalCopyNumberState: State,
    allosomalContigSet: HashSet<String>,
}

impl<'a> GermlineCNVIntervalVariantComposer<'a> {
    pub fn new(
        outputWriter: &'a mut dyn VariantContextWriter,
        sampleName: String,
        refAutosomalCopyNumberState: State,
        allosomalContigSet: HashSet<String>,
    ) -> Self {
        Self {
            outputWriter,
            sampleName,
            refAutosomalCopyNumberState,
            allosomalContigSet,
        }
    }

    fn convertLogProbabilityToPhredScore(logProbability: f64) -> i32 {
        (-10.0 * logProbability * std::f64::consts::LOG10_E).floor() as i32
    }

    pub fn calculateMAPCopyNumberState(posterior: &Distribution) -> HtsResult<State> {
        // Stream.max keeps the first state on a tie, including a tie at the MAP.
        let states = posterior.getIntegerCopyNumberStateList();
        let mut best = *states.first().ok_or_else(|| {
            Failure(
                3,
                "java.util.NoSuchElementException: No value present".into(),
            )
        })?;
        let mut value = posterior.getCopyNumberPosterior(best)?;
        for &s in &states[1..] {
            let p = posterior.getCopyNumberPosterior(s)?;
            if p.total_cmp(&value).is_gt() {
                best = s;
                value = p;
            }
        }
        Ok(best)
    }

    fn phredScores(posterior: &Distribution, map: State) -> HtsResult<Vec<i32>> {
        let largest = posterior.getCopyNumberPosterior(map)?;
        posterior
            .getIntegerCopyNumberStateList()
            .iter()
            .map(|&state| {
                Ok(Self::convertLogProbabilityToPhredScore(
                    posterior.getCopyNumberPosterior(state)? - largest,
                ))
            })
            .collect()
    }
    pub fn calculateCopyNumberPLVector(posterior: &Distribution) -> HtsResult<Vec<i32>> {
        Self::phredScores(posterior, Self::calculateMAPCopyNumberState(posterior)?)
    }
    fn secondSmallest(scores: &[i32]) -> HtsResult<i32> {
        let (mut best, mut second) = (i32::MAX, i32::MAX);
        for &s in scores {
            if s < best {
                second = best;
                best = s;
            } else if s < second {
                second = s;
            }
        }
        if best != 0 {
            return Err(Failure(3,"java.lang.IllegalStateException: Something went wrong. Smallest copy number posterior score must be 0".into()));
        }
        if scores.len() < 2 {
            return Err(Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 1 out of bounds for length 1".into(),
            ));
        }
        Ok(second)
    }
    pub fn calculateGenotypeQuality(posterior: &Distribution) -> HtsResult<i32> {
        Self::secondSmallest(&Self::calculateCopyNumberPLVector(posterior)?)
    }
}

impl GermlineCNVVariantComposer<Data> for GermlineCNVIntervalVariantComposer<'_> {
    fn outputWriter(&mut self) -> &mut dyn VariantContextWriter {
        self.outputWriter
    }
    fn composeVariantContextHeader(
        &mut self,
        dict: &SAMSequenceDictionary,
        mut lines: Vec<VCFMetadataLine>,
    ) -> HtsResult<()> {
        lines.push(
            VCFFormatHeaderLine::new(VCFConstants::GENOTYPE_KEY, 1, Kind::String, "Genotype")
                .map_err(internal)?
                .into(),
        );
        lines.push(
            VCFFormatHeaderLine::new(
                CN,
                1,
                Kind::Integer,
                "Copy number maximum a posteriori value",
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(
            VCFFormatHeaderLine::new(
                CNLP,
                VCFHeaderLineCount::UNBOUNDED,
                Kind::Integer,
                "Copy number log posterior (in Phred-scale) rounded down",
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(VCFFormatHeaderLine::new(CNQ,1,Kind::Integer,"Genotype call quality as the difference between the best and second best phred-scaled log posterior scores").map_err(internal)?.into());
        lines.push(
            VCFInfoHeaderLine::new(
                VCFConstants::END_KEY,
                1,
                Kind::Integer,
                "End coordinate of the variant",
            )
            .map_err(internal)?
            .into(),
        );
        let mut header = VCFHeader::fromMetaDataAndSamples(lines, vec![self.sampleName.clone()])
            .map_err(internal)?;
        header.setSequenceDictionary(dict).map_err(internal)?;
        self.outputWriter.writeHeader(&header).map_err(internal)
    }
    fn composeVariantContext(&self, data: &Data) -> HtsResult<VariantContext> {
        let posterior = data.getCopyNumberPosteriorDistribution();
        let map = Self::calculateMAPCopyNumberState(posterior)?;
        // The genotype quality uses the same CNLP scores that are written to VCF.
        let scores = Self::phredScores(posterior, map)?;
        let quality = Self::secondSmallest(&scores)?;
        let contig = data.getContig();
        let reference = if self.allosomalContigSet.contains(contig) {
            data.getBaselineIntegerCopyNumberState()
        } else {
            self.refAutosomalCopyNumberState
        };
        let allele = if map > reference {
            2
        } else if map < reference {
            1
        } else {
            0
        };
        let mut gb = GenotypeBuilder::new();
        gb.name(self.sampleName.as_str())
            .alleles(vec![ALL_ALLELES[allele].clone()]);
        gb.attribute(CN, map.getCopyNumber()).map_err(internal)?;
        gb.attribute(
            CNLP,
            VariantAttribute::List(scores.into_iter().map(VariantAttribute::Integer).collect()),
        )
        .map_err(internal)?;
        gb.attribute(CNQ, quality).map_err(internal)?;
        let (start, end) = (data.getStart(), data.getEnd());
        let mut builder = VariantContextBuilder::new();
        let id = format!("{VARIANT_PREFIX}_{contig}_{start}_{end}");
        builder
            .alleles(ALL_ALLELES.to_vec())
            .chr(contig)
            .start(i64::from(start))
            .stop(i64::from(end))
            .id(id.as_str())
            .attribute(VCFConstants::END_KEY, end)
            .genotypes(GenotypesContext::fromGenotypes(vec![Arc::new(gb.make())]));
        builder.makeOwned().map_err(internal)
    }
}
