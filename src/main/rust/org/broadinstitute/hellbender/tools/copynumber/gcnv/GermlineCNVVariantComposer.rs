#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{writer::VariantContextWriter, Allele, VariantContext},
        vcf::VCFMetadataLine,
    },
};
use std::sync::LazyLock;

pub const VARIANT_PREFIX: &str = "CNV";
pub static ALL_ALLELES: LazyLock<[Allele; 3]> = LazyLock::new(|| {
    [
        Allele::create(b"N", true).expect("N reference"),
        Allele::createAlternate(b"<DEL>").expect("symbolic deletion"),
        Allele::createAlternate(b"<DUP>").expect("symbolic duplication"),
    ]
});

pub trait GermlineCNVVariantComposer<DATA: crate::simple_interval::Locatable> {
    fn outputWriter(&mut self) -> &mut dyn VariantContextWriter;
    fn composeVariantContextHeader(
        &mut self,
        sequenceDictionary: &SAMSequenceDictionary,
        vcfDefaultToolHeaderLines: Vec<VCFMetadataLine>,
    ) -> HtsResult<()>;
    fn composeVariantContext(&self, data: &DATA) -> HtsResult<VariantContext>;
    fn writeAll(&mut self, dataList: &[DATA]) -> HtsResult<()> {
        for data in dataList {
            let variant = self.composeVariantContext(data)?;
            self.outputWriter().add(variant).map_err(internal)?;
        }
        Ok(())
    }
}
