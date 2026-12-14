//! GATKGenomicsDBUtils.createExportConfiguration with ValidateVariants' GenomicsDBOptions defaults.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};

const CONFIG: &str = "org/genomicsdb/model/GenomicsDBExportConfiguration$ExportConfiguration";

pub(crate) fn createExportConfiguration<'j>(
    env: &mut JNIEnv<'j>,
    workspace: &str,
    reference: &str,
    callset: &str,
    vidmap: &str,
    header: &str,
) -> HtsResult<JObject<'j>> {
    let builder_class = format!("L{CONFIG}$Builder;");
    let builder = env
        .call_static_method(CONFIG, "newBuilder", format!("(){builder_class}"), &[])?
        .l()?;
    let ws = env.new_string(workspace)?;
    for (method, value) in [
        ("setWorkspace", workspace),
        ("setReferenceGenome", reference),
        ("setVidMappingFile", vidmap),
        ("setCallsetMappingFile", callset),
        ("setVcfHeaderFilename", header),
    ] {
        let value = env.new_string(value)?;
        env.call_method(
            &builder,
            method,
            format!("(Ljava/lang/String;){builder_class}"),
            &[(&value).into()],
        )?;
    }
    for method in [
        "setProduceGTField",
        "setProduceGTWithMinPLValueForSpanningDeletions",
        "setSitesOnlyQuery",
        "setEnableSharedPosixfsOptimizations",
    ] {
        env.call_method(
            &builder,
            method,
            format!("(Z){builder_class}"),
            &[false.into()],
        )?;
    }
    let max = env
        .get_static_field(
            "htsjdk/variant/variantcontext/GenotypeLikelihoods",
            "MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED",
            "I",
        )?
        .i()?;
    for (method, value) in [
        ("setMaxDiploidAltAllelesThatCanBeGenotyped", max),
        ("setMaxGenotypeCount", 1024),
    ] {
        env.call_method(
            &builder,
            method,
            format!("(I){builder_class}"),
            &[value.into()],
        )?;
    }
    let default = env.new_string("genomicsdb_array")?;
    if env
        .call_static_method(
            "org/genomicsdb/GenomicsDBUtils",
            "isGenomicsDBArray",
            "(Ljava/lang/String;Ljava/lang/String;)Z",
            &[(&ws).into(), (&default).into()],
        )?
        .z()?
    {
        env.call_method(
            &builder,
            "setArrayName",
            format!("(Ljava/lang/String;){builder_class}"),
            &[(&default).into()],
        )?;
    } else {
        env.call_method(
            &builder,
            "setGenerateArrayNameFromPartitionBounds",
            format!("(Z){builder_class}"),
            &[true.into()],
        )?;
    }
    Ok(env
        .call_method(&builder, "build", format!("()L{CONFIG};"), &[])?
        .l()?)
}
