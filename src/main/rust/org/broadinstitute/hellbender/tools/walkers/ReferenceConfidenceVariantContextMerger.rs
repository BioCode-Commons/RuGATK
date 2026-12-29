//! Genotype merging, depth and allele reindexing from GATK 4.7.0.0's reference-confidence merger.
#![allow(non_snake_case)]
use crate::genotype_index_calculator::newToOldGenotypeMap;

pub mod native_annotations {
    use crate::{
        allele_subsetting_utils::native::{remapALengthList, remapRLengthList},
        failure::HtsResult,
    };
    use ruhtsjdk::htsjdk::variant::{variantcontext::VariantAttribute as Value, vcf::VCFHeaderLineCount};

    pub fn generateAnnotationValueVector(
        count: VCFHeaderLineCount, original: Vec<Value>, indices: &[i32],
    ) -> HtsResult<Vec<Value>> {
        match count {
            VCFHeaderLineCount::A => remapALengthList(original, indices, Value::Null),
            VCFHeaderLineCount::R => remapRLengthList(original, indices, Value::Null),
            _ => Ok(original),
        }
    }
}

/// generatePL(Genotype, int[]), receiving the original HTSJDK Genotype.getPL() result.
pub fn generatePL(
    old_pls: Option<&[i32]>,
    genotype_index_map_by_ploidy: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map=genotype_index_map_by_ploidy.ok_or("java.lang.NullPointerException: Cannot read the array length because \"genotypeIndexMapByPloidy\" is null")?;
    map.iter().map(|&i|{
        let values=old_pls.ok_or("java.lang.NullPointerException: Cannot load from int array because \"oldPLs\" is null")?;
        values.get(i as usize).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",values.len()))
    }).collect()
}

/// The PL branch of mergeRefConfidenceGenotypes, after its per-sample allele mapping.
pub fn remap_sample_pl(
    ploidy: i32,
    per_sample_indexes_of_relevant_alleles: Option<&[i32]>,
    old_pls: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map = newToOldGenotypeMap(ploidy, per_sample_indexes_of_relevant_alleles)?;
    generatePL(old_pls, Some(&map))
}
