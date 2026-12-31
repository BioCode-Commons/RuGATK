//! Count alternate-supporting reads originally aligned to a different contig.

pub(crate) const NAME: &str = "OriginalAlignment";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::ORIGINAL_CONTIG_MISMATCH_KEY]
}

/// Accumulate the upstream OriginalAlignment INFO field during the existing
/// best-allele pass. Each informative read is visited once, across all samples.
pub(crate) struct OriginalAlignment {
    allele: usize,
    pub(crate) count: i32,
}
impl OriginalAlignment {
    pub(crate) fn new(
        vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    ) -> crate::failure::HtsResult<Option<Self>> {
        use crate::{
            mutect2_filtering_engine_native::Mutect2FilteringEngine,
            variant_walker_base_native::internal,
        };
        let Some(lods) = Mutect2FilteringEngine::getTumorLogOdds(vc)? else {
            return Ok(None);
        };
        // The first maximum wins a tie. TLOD indexes alternates only.
        let Some((_, rest)) = lods.split_first() else {
            return Ok(None);
        };
        let mut top = 0;
        for (i, &value) in rest.iter().enumerate() {
            if value > lods[top] {
                top = i + 1;
            }
        }
        let allele = vc
            .getAlleles()
            .iter()
            .enumerate()
            .filter(|(_, a)| !a.isReference())
            .nth(top)
            .map(|(i, _)| i)
            .ok_or_else(|| internal("TLOD does not identify an alternate allele"))?;
        Ok(Some(Self { allele, count: 0 }))
    }
    pub(crate) fn add(
        &mut self,
        allele: usize,
        read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
        contig: &str,
    ) -> crate::failure::HtsResult<()> {
        use crate::{
            add_original_alignment_tags_native::{getOAContig, OA_TAG_NAME},
            queryname_sam::exception,
            variant_walker_base_native::internal,
        };
        if self.allele == allele {
            if let Some(oa) = read
                .getStringAttribute(OA_TAG_NAME)
                .map_err(|e| exception(e.className(), e))?
            {
                if getOAContig(oa.as_bytes()).map_err(internal)? != contig.as_bytes() {
                    self.count += 1;
                }
            }
        }
        Ok(())
    }
}
