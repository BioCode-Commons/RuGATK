//! VCF metadata contributed by the genotyping engine.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::NUMBER_OF_DISCOVERED_ALLELES_KEY,
    gatk_vcf_header_lines::GATKVCFHeaderLines, reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};

pub fn getAppropriateVCFInfoHeaders<'j>(
    env: &mut JNIEnv<'j>,
    registry: &mut GATKVCFHeaderLines,
    annotateNumberOfAllelesDiscovered: bool,
) -> HtsResult<JObject<'j>> {
    let headerInfo = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
    if annotateNumberOfAllelesDiscovered {
        let line = registry.getInfoLine(env, NUMBER_OF_DISCOVERED_ALLELES_KEY, false)?;
        env.call_method(
            &headerInfo,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&line).into()],
        )?;
    }
    Ok(headerInfo)
}
