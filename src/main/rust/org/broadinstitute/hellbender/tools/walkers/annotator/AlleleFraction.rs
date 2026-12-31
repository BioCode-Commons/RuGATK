//! FORMAT AF using the input AD or the empty likelihood matrix of a VCF-only traversal.
use super::{
    genotype_annotation::{normalizeSumToOne, GenotypeAnnotation},
    variant_annotation::VariantAnnotation,
    internal, HtsResult, Line, VC,
};
use crate::gatk_vcf_constants::ALLELE_FRACTION_KEY;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, GenotypeBuilder, VariantAttribute},
};

pub(super) struct AlleleFraction;

impl VariantAnnotation for AlleleFraction {
    fn getKeyNames(&self) -> &'static [&'static str] { &[ALLELE_FRACTION_KEY] }

    fn getDescriptions(&self) -> HtsResult<Vec<Line>> {
        let header = crate::gatk_vcf_header_lines_native::getFormatLine(ALLELE_FRACTION_KEY)?;
        Ok(vec![header.into()])
    }
}

impl GenotypeAnnotation for AlleleFraction {
    fn annotate(&mut self, vc: &VC, g: &Genotype, gb: &mut GenotypeBuilder) -> HtsResult<()> {
        if !g.isCalled() || g.hasExtendedAttribute(ALLELE_FRACTION_KEY) { return Ok(()); }
        let af = if let Some(ad) = g.getAD() {
            let mut values = ad.iter().map(|&n| f64::from(n)).collect::<Vec<_>>();
            normalizeSumToOne(&mut values)?;
            if values.is_empty() {
                return Err(crate::queryname_sam::exception("java.lang.IllegalArgumentException", "1 > 0"));
            }
            values.remove(0);
            values
        } else {
            // DepthPerAlleleBySample finds no informative supporting reads.
            vec![f64::NAN; vc.getAlternateAlleles().len()]
        };
        gb.attribute(ALLELE_FRACTION_KEY, VariantAttribute::Doubles(af)).map_err(internal)?;
        Ok(())
    }
}
