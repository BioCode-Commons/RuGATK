//! Default somatic read annotations. The caller passes a separate fragment
//! projection for FAD and orientation counts, never for read-based AD or DP.
use super::{failure, GenotypeAnnotation, ReadEvidence, VariantAnnotatorEngine};
use crate::{
    allele_likelihoods_native::{bestAllelesBreakingTies, MarginalizedReads},
    base_quality_rank_sum_test, coverage_native,
    failure::HtsResult,
    gatk_vcf_constants::AS_SB_TABLE_KEY,
    genotyping_data::BorrowedReadLikelihoods,
    likelihood_matrix::LikelihoodMatrix,
    per_allele_annotation::{self as median, PerAlleleAnnotation as Key},
    queryname_sam::sam_error,
    read_pos_rank_sum_test::native::getReadPosition,
    strand_bias_utils_native as strands,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMRecord,
    variant::{
        variantcontext::{VariantAttribute, VariantContext, VariantContextBuilder},
        vcf::VCFConstants,
    },
};
use std::borrow::Borrow;

#[derive(Default, Clone)]
struct Support {
    base: Vec<i32>,
    fragment: Vec<i32>,
    mapping: Vec<i32>,
    position: Vec<i32>,
}
impl Support {
    fn add(&mut self, r: &SAMRecord, vc: &VariantContext) -> HtsResult<()> {
        let map = r.getMappingQuality();
        if matches!(map, 0 | 255) {
            return Ok(());
        }
        self.mapping.push(map);
        self.fragment.push(r.getInferredInsertSize().wrapping_abs());
        if r.getAlignmentStart() <= vc.getStart()
            && r.getAlignmentEnd().map_err(sam_error)? >= vc.getStart()
        {
            if let Some(v) = base_quality_rank_sum_test::fromRead(r, vc)? {
                self.base.push(v as i32);
            }
            if let Some(v) = getReadPosition(r, vc)? {
                self.position.push(v as i32);
            }
        }
        Ok(())
    }
}
impl VariantAnnotatorEngine {
    pub(crate) fn annotateSomaticReads<R: Borrow<SAMRecord>>(
        &mut self,
        vc: VariantContext,
        names: &[&str],
        samples: &[&[R]],
        byRead: &[MarginalizedReads<'_>],
        args: &crate::m2_argument_collection::M2ArgumentCollection,
    ) -> HtsResult<VariantContext> {
        if samples.len() != byRead.len() || names.len() != byRead.len() {
            return Err(failure("Somatic read sample count mismatch"));
        }
        use crate::gatk_annotation_registry::annotation::original_alignment;
        let mut original = if args.usesAnnotation(original_alignment::NAME) {
            original_alignment::OriginalAlignment::new(&vc)?
        } else {
            None
        };
        let alleles = vc.getAlleles();
        let n = alleles.len();
        let mut values = vec![Support::default(); n];
        let mut totals = vec![[0i32; 2]; n];
        let mut records = Vec::with_capacity(samples.len());
        let mut matrices = Vec::with_capacity(samples.len());
        for (reads, r) in samples.iter().zip(byRead) {
            let sample = r.sampleMatrix();
            if sample.values.len() != n || !r.isNaturalLog {
                return Err(failure(
                    "Expected somatic allele likelihoods in natural log units",
                ));
            }
            let selected = r
                .evidence()
                .iter()
                .map(|&id| {
                    reads
                        .get(id)
                        .map(Borrow::borrow)
                        .ok_or_else(|| failure("Missing somatic read"))
                })
                .collect::<HtsResult<Vec<&SAMRecord>>>()?;
            let rows = sample
                .values
                .iter()
                .map(|v| {
                    v.get(..sample.evidenceCount)
                        .ok_or_else(|| failure("Missing likelihood column"))
                })
                .collect::<HtsResult<Vec<_>>>()?;
            let m = LikelihoodMatrix::new(&rows, sample.evidenceCount as i32).map_err(failure)?;
            let mut table = vec![[0i32; 2]; n];
            for (best, &read) in bestAllelesBreakingTies(
                m,
                alleles.iter().position(|a| a.isReference()),
                r.isNaturalLog,
            )
            .zip(&selected)
            {
                if !best.isInformative() {
                    continue;
                }
                let i = best
                    .allele
                    .ok_or_else(|| failure("Missing informative allele"))?;
                if let Some(counter) = &mut original {
                    counter.add(i, read, vc.getContig())?;
                }
                table[i][usize::from(read.getReadNegativeStrandFlag())] += 1;
                values[i].add(read, &vc)?;
            }
            strands::combineSample(&mut totals, &table);
            records.push(selected);
            matrices.push(sample);
        }
        let refs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let evidence = ReadEvidence {
            likelihoods: BorrowedReadLikelihoods {
                alleles,
                matrices: &matrices,
            },
            sampleNames: names,
            reads: &refs,
            isNaturalLog: true,
        };
        evidence.validate()?;
        use GenotypeAnnotation::{DepthPerAlleleBySample, DepthPerSampleHC, StrandBiasBySample};
        let mut selected = Vec::with_capacity(3);
        if args.usesAnnotation("DepthPerAlleleBySample") {
            selected.push(DepthPerAlleleBySample);
        }
        if args.usesAnnotation("DepthPerSampleHC") {
            selected.push(DepthPerSampleHC);
        }
        if args.usesAnnotation("StrandBiasBySample") {
            selected.push(StrandBiasBySample);
        }
        let gs = self.annotateGenotypes(&vc, &evidence, &selected, &mut |m| eprintln!("{m}"))?;
        let depth = coverage_native::annotate(Some(&evidence.likelihoods));
        let mut b = VariantContextBuilder::fromOwnedVariant(vc);
        b.genotypes(gs);
        if let Some(counter) = original {
            b.attribute(original_alignment::getKeyNames()[0], counter.count);
        }
        if let Some(dp) = depth.filter(|_| args.usesAnnotation("Coverage")) {
            b.attribute(VCFConstants::DEPTH_KEY, dp);
        }
        if args.usesAnnotation("AS_StrandBiasMutectAnnotation") {
            b.attribute(AS_SB_TABLE_KEY, strands::makeRawAnnotationString(&totals));
        }
        for key in [
            Key::BaseQuality,
            Key::FragmentLength,
            Key::MappingQuality,
            Key::ReadPosition,
        ] {
            let name = match key {
                Key::BaseQuality => "BaseQuality",
                Key::FragmentLength => "FragmentLength",
                Key::MappingQuality => "MappingQuality",
                Key::ReadPosition => "ReadPosition",
            };
            if !args.usesAnnotation(name) {
                continue;
            }
            let skip = usize::from(matches!(key, Key::ReadPosition));
            let integers = values
                .iter()
                .skip(skip)
                .map(|a| match key {
                    Key::BaseQuality => median::base_quality::aggregate(&a.base),
                    Key::FragmentLength => median::fragment_length::aggregate(&a.fragment),
                    Key::MappingQuality => crate::mapping_quality::aggregate(a.mapping.is_empty())
                        .unwrap_or_else(|| crate::math_utils::median(&a.mapping)),
                    Key::ReadPosition => median::read_position::aggregate(&a.position),
                })
                .collect();
            b.attribute(key.getVcfKey(), VariantAttribute::Integers(integers));
        }
        b.makeOwned().map_err(failure)
    }
}
