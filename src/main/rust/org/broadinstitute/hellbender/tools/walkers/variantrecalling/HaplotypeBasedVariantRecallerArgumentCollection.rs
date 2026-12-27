//! HaplotypeBasedVariantRecallerArgumentCollection.java, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::path::PathBuf;

pub struct HaplotypeBasedVariantRecallerArgumentCollection {
    pub alleleVcfFile: String,
    pub haplotypesBamFile: String,
    pub matrixCsvFile: PathBuf,
}
impl HaplotypeBasedVariantRecallerArgumentCollection {
    pub const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("alleles-file-vcf", "", false, false).required(),
        Spec::new("haplotypes-file-bam", "", false, false).required(),
        Spec::new("matrix-file-csv", "", false, false).required(),
    ];
    pub fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let field = |k| {
            args.get(k)
                .ok_or_else(|| Failure(1, format!("Argument '{k}' is required.")))
        };
        Ok(Self {
            alleleVcfFile: field("alleles-file-vcf")?.to_owned(),
            haplotypesBamFile: field("haplotypes-file-bam")?.to_owned(),
            matrixCsvFile: PathBuf::from(field("matrix-file-csv")?),
        })
    }
}
