//! FILTER header lookup from the GATKVCFHeaderLines registry.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::*, java_stack_trace::Site, numt_diagnostics::native_error,
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::{
    collections::HashMap,
    sync::{Mutex, OnceLock},
};
pub(crate) fn getFilterLine<'j>(env: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
    let (key,description)=match name {
        LOW_QUAL_FILTER_NAME=>(LOW_QUAL_FILTER_NAME,"Low quality"),
        "PASS"=>("PASS","Site contains at least one allele that passes filters"),
        NAY_FROM_YNG=>(NAY_FROM_YNG,"Considered a NAY in the Yay, Nay, Grey table"),
        EXCESS_ALLELES=>(EXCESS_ALLELES,"Site has an excess of alternate alleles based on the input threshold"),
        NO_HQ_GENOTYPES=>(NO_HQ_GENOTYPES,"Site has no high quality variant genotypes"),
        EXCESS_HET_KEY=>(EXCESS_HET_KEY,"Site has excess het value larger than the threshold"),
        ALIGNMENT_ARTIFACT_FILTER_NAME=>(ALIGNMENT_ARTIFACT_FILTER_NAME,"Alignment artifact"),
        CLUSTERED_EVENTS_FILTER_NAME=>(CLUSTERED_EVENTS_FILTER_NAME,"Clustered events observed in the tumor"),
        GERMLINE_RISK_FILTER_NAME=>(GERMLINE_RISK_FILTER_NAME,"Evidence indicates this site is germline, not somatic"),
        PON_FILTER_NAME=>(PON_FILTER_NAME,"Blacklisted site in panel of normals"),
        TUMOR_EVIDENCE_FILTER_NAME=>(TUMOR_EVIDENCE_FILTER_NAME,"Mutation does not meet likelihood threshold"),
        POLYMERASE_SLIPPAGE=>(POLYMERASE_SLIPPAGE,"Site filtered due to contraction of short tandem repeat region"),
        MULTIALLELIC_FILTER_NAME=>(MULTIALLELIC_FILTER_NAME,"Site filtered because too many alt alleles pass tumor LOD"),
        STRAND_ARTIFACT_FILTER_NAME=>(STRAND_ARTIFACT_FILTER_NAME,"Evidence for alt allele comes from one read direction only"),
        ARTIFACT_IN_NORMAL_FILTER_NAME=>(ARTIFACT_IN_NORMAL_FILTER_NAME,"artifact_in_normal"),
        MEDIAN_BASE_QUALITY_FILTER_NAME=>(MEDIAN_BASE_QUALITY_FILTER_NAME,"alt median base quality"),
        MEDIAN_MAPPING_QUALITY_FILTER_NAME=>(MEDIAN_MAPPING_QUALITY_FILTER_NAME,"ref - alt median mapping quality"),
        MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME=>(MEDIAN_FRAGMENT_LENGTH_DIFFERENCE_FILTER_NAME,"abs(ref - alt) median fragment length"),
        READ_POSITION_FILTER_NAME=>(READ_POSITION_FILTER_NAME,"median distance of alt variants from end of reads"),
        CONTAMINATION_FILTER_NAME=>(CONTAMINATION_FILTER_NAME,"contamination"),
        DUPLICATED_EVIDENCE_FILTER_NAME=>(DUPLICATED_EVIDENCE_FILTER_NAME,"evidence for alt allele is overrepresented by apparent duplicates"),
        READ_ORIENTATION_ARTIFACT_FILTER_NAME=>(READ_ORIENTATION_ARTIFACT_FILTER_NAME,"orientation bias detected by the orientation bias mixture model"),
        BAD_HAPLOTYPE_FILTER_NAME=>(BAD_HAPLOTYPE_FILTER_NAME,"Variant near filtered variant on same haplotype."),
        STRICT_STRAND_BIAS_FILTER_NAME=>(STRICT_STRAND_BIAS_FILTER_NAME,"Evidence for alt allele is not represented in both directions"),
        N_RATIO_FILTER_NAME=>(N_RATIO_FILTER_NAME,"Ratio of N to alt exceeds specified ratio"),
        ALLELE_FRACTION_FILTER_NAME=>(ALLELE_FRACTION_FILTER_NAME,"Allele fraction is below specified threshold"),
        POSSIBLE_NUMT_FILTER_NAME=>(POSSIBLE_NUMT_FILTER_NAME,"Allele depth is below expected coverage of NuMT in autosome"),
        LOW_HET_FILTER_NAME=>(LOW_HET_FILTER_NAME,"All low heteroplasmy sites are filtered when at least x low het sites pass all other filters"),
        FAIL=>(FAIL,"Fail the site if all alleles fail but for different reasons."),
        SITE_LEVEL_FILTERS=>(SITE_LEVEL_FILTERS,"There are no allele specific filters that apply to this allele. Only site level filters apply."),
        _=>return Err(native_error(env,"java.lang.IllegalStateException","java/lang/IllegalStateException",&format!("No VCF FILTER header line found for key {name}"),&[Site::new("org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines","getFilterLine","GATKVCFHeaderLines.java",48)])?),
    };
    static FILTER_LINES: OnceLock<Mutex<HashMap<&'static str, GlobalRef>>> = OnceLock::new();
    let mut registry = FILTER_LINES
        .get_or_init(Mutex::default)
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some(line) = registry.get(key) {
        return Ok(env.new_local_ref(line)?);
    }
    let id = env.new_string(key)?;
    let doc = env.new_string(description)?;
    let line = env.new_object(
        "htsjdk/variant/vcf/VCFFilterHeaderLine",
        "(Ljava/lang/String;Ljava/lang/String;)V",
        &[(&id).into(), (&doc).into()],
    )?;
    registry.insert(key, env.new_global_ref(&line)?);
    Ok(line)
}
