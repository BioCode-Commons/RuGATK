//! Variant-context operations used by VariantsToTable.
#![allow(non_snake_case)]
use crate::base_utils::{BaseSubstitutionType, SNPSubstitutionType};
use jni::{
    errors::{Error, Result},
    objects::{JByteArray, JObject, JString},
    JNIEnv,
};

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypeMergeType {
    UNIQUIFY,
    PRIORITIZE,
    UNSORTED,
    REQUIRE_UNIQUE,
}

pub fn mergedSampleName<'j>(
    env: &mut JNIEnv<'j>,
    trackName: &JObject,
    sampleName: &JObject,
    uniquify: bool,
) -> Result<JObject<'j>> {
    if !uniquify {
        return env.new_local_ref(sampleName);
    }
    let builder = env.new_object("java/lang/StringBuilder", "()V", &[])?;
    let dot = env.new_string(".")?;
    for part in [sampleName, dot.as_ref(), trackName] {
        env.call_method(
            &builder,
            "append",
            "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
            &[part.into()],
        )?;
    }
    env.call_method(builder, "toString", "()Ljava/lang/String;", &[])?
        .l()
}

fn non_null(env: &mut JNIEnv, context: &JObject) -> Result<()> {
    if context.is_null() {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "Null object is not allowed here.",
        )?;
        return Err(Error::JavaException);
    }
    Ok(())
}

fn first_base(env: &mut JNIEnv, allele: &JObject) -> Result<u8> {
    let bases = JByteArray::from(env.call_method(allele, "getBases", "()[B", &[])?.l()?);
    let mut first = [0_i8];
    env.get_byte_array_region(&bases, 0, &mut first)?;
    Ok(first[0] as u8)
}

pub fn getSNPSubstitutionType(env: &mut JNIEnv, context: &JObject) -> Result<BaseSubstitutionType> {
    non_null(env, context)?;
    if !env.call_method(context, "isSNP", "()Z", &[])?.z()?
        || !env.call_method(context, "isBiallelic", "()Z", &[])?.z()?
    {
        let display = JString::from(
            env.call_method(context, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let display: String = env.get_string(&display)?.into();
        env.throw_new(
            "java/lang/IllegalArgumentException",
            format!("Requested SNP substitution type for bialleic non-SNP {display}"),
        )?;
        return Err(Error::JavaException);
    }
    let reference = env
        .call_method(
            context,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[],
        )?
        .l()?;
    let r = first_base(env, &reference)?;
    let alt = env
        .call_method(
            context,
            "getAlternateAllele",
            "(I)Lhtsjdk/variant/variantcontext/Allele;",
            &[0.into()],
        )?
        .l()?;
    Ok(SNPSubstitutionType(r, first_base(env, &alt)?))
}

pub fn isTransition(env: &mut JNIEnv, context: &JObject) -> Result<bool> {
    non_null(env, context)?;
    Ok(getSNPSubstitutionType(env, context)? == BaseSubstitutionType::Transition)
}

use crate::{
    logging_utils,
    reference_types::{text, HtsResult},
};
pub(crate) fn createVCFWriter<'j>(
    env: &mut JNIEnv<'j>,
    outPath: &JObject,
    referenceDictionary: &JObject,
    createMD5: bool,
    options: &[&str],
) -> HtsResult<JObject<'j>> {
    const BUILDER: &str = "htsjdk/variant/variantcontext/writer/VariantContextWriterBuilder";
    const OUTPUT_TYPE: &str =
        "htsjdk/variant/variantcontext/writer/VariantContextWriterBuilder$OutputType";
    const TYPE_SIG: &str =
        "Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder$OutputType;";
    const OPTION: &str = "htsjdk/variant/variantcontext/writer/Options";
    crate::utils::nonNull(outPath)?;
    let builder = env.new_object(BUILDER, "()V", &[])?;
    env.call_method(
        &builder,
        "clearOptions",
        "()Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;",
        &[],
    )?;
    env.call_method(
        &builder,
        "setOutputPath",
        "(Ljava/nio/file/Path;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;",
        &[outPath.into()],
    )?;
    let outputType = env.call_static_method(BUILDER, "determineOutputTypeFromFile", "(Ljava/nio/file/Path;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder$OutputType;", &[outPath.into()])?.l()?;
    let unspecified = env
        .get_static_field(OUTPUT_TYPE, "UNSPECIFIED", TYPE_SIG)?
        .l()?;
    if env.is_same_object(outputType, unspecified)? {
        let name = env
            .call_method(outPath, "getFileName", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let name = env
            .call_method(name, "toString", "()Ljava/lang/String;", &[])?
            .l()?;
        let ext = env
            .call_static_method(
                "org/apache/commons/io/FilenameUtils",
                "getExtension",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&name).into()],
            )?
            .l()?;
        let ext = text(env, &ext, "toString")?;
        logging_utils::log(env, "org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils", "warn", &format!("Can't determine output variant file format from output file extension \"{ext}\". Defaulting to VCF."))?;
        let vcf = env.get_static_field(OUTPUT_TYPE, "VCF", TYPE_SIG)?.l()?;
        env.call_method(&builder, "setOutputFileType", "(Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder$OutputType;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;", &[(&vcf).into()])?;
    }
    if createMD5 {
        env.call_method(
            &builder,
            "setCreateMD5",
            "()Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;",
            &[],
        )?;
    }
    if !referenceDictionary.is_null() {
        env.call_method(&builder, "setReferenceDictionary", "(Lhtsjdk/samtools/SAMSequenceDictionary;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;", &[referenceDictionary.into()])?;
    }
    for opt in options {
        let option = env
            .get_static_field(
                OPTION,
                *opt,
                "Lhtsjdk/variant/variantcontext/writer/Options;",
            )?
            .l()?;
        env.call_method(&builder, "setOption", "(Lhtsjdk/variant/variantcontext/writer/Options;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriterBuilder;", &[(&option).into()])?;
    }
    Ok(env
        .call_method(
            builder,
            "build",
            "()Lhtsjdk/variant/variantcontext/writer/VariantContextWriter;",
            &[],
        )?
        .l()?)
}

pub(crate) fn getDefaultVCFHeaderLines<'j>(
    env: &mut JNIEnv<'j>,
    toolkitShortName: &str,
    toolName: &str,
    versionString: &str,
    dateTime: &str,
    cmdLine: &str,
) -> HtsResult<JObject<'j>> {
    let lines = env.new_object("java/util/HashSet", "()V", &[])?;
    let map = env.new_object("java/util/HashMap", "(I)V", &[4.into()])?;
    for (key, value) in [
        ("ID", toolName),
        ("Version", versionString),
        ("Date", dateTime),
        ("CommandLine", cmdLine),
    ] {
        let k = env.new_string(key)?;
        let v = env.new_string(value)?;
        env.call_method(
            &map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&k).into(), (&v).into()],
        )?;
    }
    let source = env.new_string("source")?;
    let tool = env.new_string(toolName)?;
    let source = env.new_object(
        "htsjdk/variant/vcf/VCFHeaderLine",
        "(Ljava/lang/String;Ljava/lang/String;)V",
        &[(&source).into(), (&tool).into()],
    )?;
    let key = env.new_string(format!("{toolkitShortName}CommandLine"))?;
    let line = env.new_object(
        "htsjdk/variant/vcf/VCFSimpleHeaderLine",
        "(Ljava/lang/String;Ljava/util/Map;)V",
        &[(&key).into(), (&map).into()],
    )?;
    for line in [source, line] {
        env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
    }
    Ok(lines)
}
