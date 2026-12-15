//! Immutable GenomicsDB export settings for the feature reader.
#![allow(non_snake_case)]
pub use crate::genomicsdb_argument_collection::GenomicsDBArgumentCollection;
use crate::reference_types::{Failure, HtsResult};

// GenotypeCalculationArgumentCollection defaults in GATK 4.7.0.0.
pub const DEFAULT_MAX_ALTERNATE_ALLELES: i32 = 6;
pub const DEFAULT_MAX_GENOTYPE_COUNT: i32 = 1024;

#[derive(Clone, Copy)]
pub struct GenomicsDBOptions<'a> {
    pub(crate) args: GenomicsDBArgumentCollection,
    pub(crate) reference: Option<&'a str>,
    pub(crate) maxGenotypeCount: i32,
}

impl Default for GenomicsDBOptions<'_> {
    fn default() -> Self {
        Self {
            args: GenomicsDBArgumentCollection::default(),
            reference: None,
            maxGenotypeCount: DEFAULT_MAX_GENOTYPE_COUNT,
        }
    }
}

impl<'a> GenomicsDBOptions<'a> {
    pub fn new(
        reference: Option<&'a str>,
        args: GenomicsDBArgumentCollection,
        maxAlternateAlleles: i32,
        maxGenotypeCount: i32,
    ) -> HtsResult<Self> {
        // Java int subtraction reserves one allele for <NON_REF>.
        if args.maxDiploidAltAllelesThatCanBeGenotyped.wrapping_sub(1) < maxAlternateAlleles {
            return Err(Failure(
                2,
                concat!(
                "Bad input: GenomicsDB max alternate alleles (genomicsdb-max-alternate-alleles) ",
                "must be at least one greater than genotype calculation max alternate alleles ",
                "(max-alternate-alleles), accounting for the non-ref allele"
            )
                .into(),
            ));
        }
        Ok(Self {
            args,
            reference,
            maxGenotypeCount,
        })
    }

    pub fn withArguments(
        reference: Option<&'a str>,
        args: GenomicsDBArgumentCollection,
    ) -> HtsResult<Self> {
        Self::new(
            reference,
            args,
            DEFAULT_MAX_ALTERNATE_ALLELES,
            DEFAULT_MAX_GENOTYPE_COUNT,
        )
    }

    /// GenotypeGVCFs.getGenomicsDBOptions requests called genotypes even if
    /// --call-genotypes was false, to disambiguate hom-ref calls lacking PLs.
    pub fn forGenotypeGVCFs(
        reference: Option<&'a str>,
        args: &mut GenomicsDBArgumentCollection,
        maxAlternateAlleles: i32,
        maxGenotypeCount: i32,
    ) -> HtsResult<Self> {
        args.callGenotypes = true;
        Self::new(reference, *args, maxAlternateAlleles, maxGenotypeCount)
    }
}
