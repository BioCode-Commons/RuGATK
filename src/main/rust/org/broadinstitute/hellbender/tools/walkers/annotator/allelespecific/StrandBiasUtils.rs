//! StrandBiasUtils.java. Per-allele strand-count vectors in a somatic VCF.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::{decodeAnyASList,decodeAnyASListWithRawDelim},
    failure::HtsResult, gatk_vcf_constants::AS_SB_TABLE_KEY, queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::lang::{integer,j_str::JStr};

pub(crate) fn getSBsForAlleles(vc:&VariantContext)->HtsResult<Vec<Vec<i32>>> {
    let Some(sb)=vc.getAttributeAsString(AS_SB_TABLE_KEY,None) else {return Ok(Vec::new())};
    decodeAnyASListWithRawDelim(&sb).into_iter().map(|pair|{
        decodeAnyASList(&pair).into_iter().map(|raw| {
            let field=raw.trim_matches(|c|c<=' ');
            integer::parseInt(&JStr::from(field)).map_err(|_|exception(
                "java.lang.NumberFormatException",format!("For input string: \"{field}\"")
            ))
        }).collect()
    }).collect()
}

pub(crate) fn encode(values:&[i32])->String {
    values.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
}

/// GATK applies the strict minimum to each sample before merging its counts.
pub(crate) fn combineSample(totals:&mut [[i32;2]],sample:&[[i32;2]]) {
 if sample.iter().flatten().sum::<i32>()>2{
 for (a,b) in totals.iter_mut().zip(sample){a[0]+=b[0];a[1]+=b[1];}
 }
}
pub(crate) fn makeRawAnnotationString(table:&[[i32;2]])->String {
 table.iter().map(|v|encode(v)).collect::<Vec<_>>().join("|")
}
#[cfg(test)]
mod somatic_tests {
 use super::*;
 #[test]
 fn strand_minimum_applies_before_pooling(){
 let mut sum=[[0,0];3];combineSample(&mut sum,&[[1,0],[0,1],[0,0]]);combineSample(&mut sum,&[[0,2],[0,0],[1,0]]);
 assert_eq!(makeRawAnnotationString(&sum),"0,2|0,0|1,0");
 }
}
