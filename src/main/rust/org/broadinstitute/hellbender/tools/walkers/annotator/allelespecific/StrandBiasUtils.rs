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
