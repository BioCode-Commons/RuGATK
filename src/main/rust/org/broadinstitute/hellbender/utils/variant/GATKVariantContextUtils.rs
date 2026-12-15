//! Variant-context operations used by VariantsToTable.
#![allow(non_snake_case)]
use crate::base_utils::{BaseSubstitutionType, SNPSubstitutionType};
use jni::{
    errors::{Error, Result},
    objects::{
        GlobalRef, JByteArray, JClass, JMethodID, JObject, JStaticMethodID, JString, JValue,
        WeakRef,
    },
    signature::{Primitive, ReturnType},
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
    use crate::java_stack_trace::{AtJavaSite, Site};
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
        )
        .at_pending(
            env,
            Site::new(
                "org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils",
                "createVCFWriter",
                "GATKVariantContextUtils.java",
                128,
            ),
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

/// Build the padded allele sequences, normalize them and retain HTSJDK's allele/hash ordering.
pub fn leftAlignAndTrim<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject<'j>,
    reference: &JObject,
    maxLeadingBases: i32,
    trim: bool,
) -> Result<JObject<'j>> {
    if !env.call_method(vc, "isIndel", "()Z", &[])?.z()? || maxLeadingBases <= 0 {
        return env.new_local_ref(vc);
    }
    leftAlignAndTrimIndel(env, vc, reference, maxLeadingBases, trim)
}

struct IndelReadMethods {
    interval_class: WeakRef,
    interval_constructor: JMethodID,
    start: JMethodID,
    end: JMethodID,
    contig: JMethodID,
    alleles: JMethodID,
    list_size: JMethodID,
    list_get: JMethodID,
    reference_bases: JMethodID,
    allele_class: WeakRef,
    allele_length: JMethodID,
    allele_bases: JMethodID,
}

impl IndelReadMethods {
    fn resolve(env: &mut JNIEnv, interval: &JClass) -> Result<Self> {
        let vc = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;
        let allele = env.find_class("htsjdk/variant/variantcontext/Allele")?;
        let list = env.find_class("java/util/List")?;
        Ok(Self {
            interval_class: env
                .new_weak_ref(interval)?
                .ok_or(Error::NullPtr("SimpleInterval class"))?,
            interval_constructor: env.get_method_id(
                interval,
                "<init>",
                "(Ljava/lang/String;II)V",
            )?,
            start: env.get_method_id(&vc, "getStart", "()I")?,
            end: env.get_method_id(&vc, "getEnd", "()I")?,
            contig: env.get_method_id(&vc, "getContig", "()Ljava/lang/String;")?,
            alleles: env.get_method_id(&vc, "getAlleles", "()Ljava/util/List;")?,
            list_size: env.get_method_id(&list, "size", "()I")?,
            list_get: env.get_method_id(&list, "get", "(I)Ljava/lang/Object;")?,
            reference_bases: env.get_method_id(
                "org/broadinstitute/hellbender/engine/ReferenceContext",
                "getBases",
                "(Lorg/broadinstitute/hellbender/utils/SimpleInterval;)[B",
            )?,
            allele_class: env
                .new_weak_ref(&allele)?
                .ok_or(Error::NullPtr("Allele class"))?,
            allele_length: env.get_method_id(&allele, "length", "()I")?,
            allele_bases: env.get_method_id(&allele, "getBases", "()[B")?,
        })
    }
}

pub(crate) fn leftAlignAndTrimIndel<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject<'j>,
    reference: &JObject,
    maxLeadingBases: i32,
    trim: bool,
) -> Result<JObject<'j>> {
    static FIRST: std::sync::OnceLock<IndelReadMethods> = std::sync::OnceLock::new();
    let interval = env.find_class("org/broadinstitute/hellbender/utils/SimpleInterval")?;
    if let Some(methods) = FIRST.get() {
        if methods.interval_class.is_same_object(env, &interval)? {
            return normalizeIndel(
                env,
                vc,
                reference,
                maxLeadingBases,
                trim,
                &interval,
                methods,
            );
        }
    }
    let methods = IndelReadMethods::resolve(env, &interval)?;
    match FIRST.set(methods) {
        Ok(()) => normalizeIndel(
            env,
            vc,
            reference,
            maxLeadingBases,
            trim,
            &interval,
            FIRST.get().expect("initialized indel methods"),
        ),
        Err(methods) => normalizeIndel(
            env,
            vc,
            reference,
            maxLeadingBases,
            trim,
            &interval,
            &methods,
        ),
    }
}

fn normalizeIndel<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject<'j>,
    reference: &JObject,
    maxLeadingBases: i32,
    trim: bool,
    interval_class: &JClass,
    m: &IndelReadMethods,
) -> Result<JObject<'j>> {
    let allele_class = JClass::from(
        m.allele_class
            .upgrade_local(env)?
            .ok_or(Error::NullPtr("Allele class"))?,
    );
    let mut leading = maxLeadingBases.min(10);
    loop {
        // Match upstream's virtual property reads when the reference window expands.
        // These IDs are declared by the original classes and the loader stays live during this call.
        let start = unsafe {
            env.call_method_unchecked(vc, m.start, ReturnType::Primitive(Primitive::Int), &[])
        }?
        .i()?;
        let refStart = start.wrapping_sub(leading).max(1);
        let contig =
            unsafe { env.call_method_unchecked(vc, m.contig, ReturnType::Object, &[]) }?.l()?;
        let end = unsafe {
            env.call_method_unchecked(vc, m.end, ReturnType::Primitive(Primitive::Int), &[])
        }?
        .i()?;
        let interval = unsafe {
            env.new_object_unchecked(
                interval_class,
                m.interval_constructor,
                &[
                    JValue::from(&contig).as_jni(),
                    JValue::from(refStart).as_jni(),
                    JValue::from(end).as_jni(),
                ],
            )
        }?;
        if reference.is_null() {
            return crate::annotation_trace::null_error(env, "Cannot invoke \"org.broadinstitute.hellbender.engine.ReferenceContext.getBases(org.broadinstitute.hellbender.utils.SimpleInterval)\" because \"ref\" is null");
        }
        let bases = JByteArray::from(
            unsafe {
                env.call_method_unchecked(
                    reference,
                    m.reference_bases,
                    ReturnType::Object,
                    &[JValue::from(&interval).as_jni()],
                )
            }?
            .l()?,
        );
        let refSeq = env.convert_byte_array(&bases)?;
        let observed_start = unsafe {
            env.call_method_unchecked(vc, m.start, ReturnType::Primitive(Primitive::Int), &[])
        }?
        .i()?;
        let offset = observed_start.wrapping_sub(refStart);
        let alleles =
            unsafe { env.call_method_unchecked(vc, m.alleles, ReturnType::Object, &[]) }?.l()?;
        if alleles.is_null() {
            return crate::annotation_trace::null_error(env, "Cannot invoke \"java.util.List.stream()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getAlleles()\" is null");
        }
        let count = unsafe {
            env.call_method_unchecked(
                &alleles,
                m.list_size,
                ReturnType::Primitive(Primitive::Int),
                &[],
            )
        }?
        .i()?;
        let mut sequences = Vec::with_capacity(count as usize);

        let mut ranges = Vec::with_capacity(count as usize);

        for n in 0..count {
            let (sequence, range) = env.with_local_frame(8, |env| -> Result<_> {
                let allele = unsafe { env.call_method_unchecked(&alleles,m.list_get,ReturnType::Object,
                    &[JValue::from(n).as_jni()]) }?.l()?;
                // Lists are erased. Use an ID on a non-null receiver only after checking the released interface.
                let typed = !allele.is_null() && env.is_instance_of(&allele, &allele_class)?;
                let length = if typed {
                    unsafe { env.call_method_unchecked(&allele,m.allele_length,ReturnType::Primitive(Primitive::Int),&[]) }?.i()?
                } else {
                    env.call_method(&allele, "length", "()I", &[])?.i()?
                };

                let total = offset.wrapping_add(length);

                if total < 0 {
                    env.throw_new("java/lang/NegativeArraySizeException", total.to_string())?;

                    return Err(Error::JavaException);
                }
                let mut sequence = vec![0; total as usize];

                if offset > refSeq.len() as i32 {
                    env.throw_new(
                        "java/lang/ArrayIndexOutOfBoundsException",
                        format!(
                            "arraycopy: last source index {offset} out of bounds for byte[{}]",
                            refSeq.len()
                        ),
                    )?;

                    return Err(Error::JavaException);
                }
                sequence[..offset as usize].copy_from_slice(&refSeq[..offset as usize]);

                let array = if typed {
                    unsafe { env.call_method_unchecked(&allele,m.allele_bases,ReturnType::Object,&[]) }?.l()?
                } else {
                    env.call_method(&allele, "getBases", "()[B", &[])?.l()?
                };
                let a = JByteArray::from(array);
                let available = env.get_array_length(&a)?;
                if length > available {
                    env.throw_new("java/lang/ArrayIndexOutOfBoundsException",format!(
                        "arraycopy: last source index {length} out of bounds for byte[{available}]"))?;
                    return Err(Error::JavaException);
                }
                let suffix = &mut sequence[offset as usize..];
                // Java jbyte and Rust u8 have identical layout and all bit patterns are valid.
                let suffix = unsafe { std::slice::from_raw_parts_mut(suffix.as_mut_ptr().cast::<i8>(),suffix.len()) };
                env.get_byte_array_region(&a,0,suffix)?;
                Ok((sequence, offset + 1..total))
            })?;

            sequences.push(sequence);

            ranges.push(range);
        }
        if ranges.iter().any(|r| r.start > r.end) {
            env.throw_new(
                "java/lang/IllegalArgumentException",
                "the range size cannot be negative",
            )?;

            return Err(Error::JavaException);
        }
        let (left, right) =
            crate::alignment_utils::normalizeAlleles(&sequences, &mut ranges, offset, trim)
                .map_err(|e| {
                    let class = match e {
                        crate::alignment_utils::AlignmentError::ArrayIndexOutOfBounds(_) => {
                            "java/lang/ArrayIndexOutOfBoundsException"
                        }
                        _ => "java/lang/IllegalArgumentException",
                    };

                    let _ = env.throw_new(class, e.to_string());

                    Error::JavaException
                })?;

        if left == 0 && right == 0 {
            return env.new_local_ref(vc);
        }
        if left == offset && leading < maxLeadingBases {
            leading = leading.wrapping_mul(2).min(maxLeadingBases);

            env.delete_local_ref(interval)?;

            env.delete_local_ref(bases)?;

            continue;
        }
        let map = env.new_object("java/util/HashMap", "()V", &[])?;

        for (n, sequence) in sequences.iter().enumerate() {
            env.with_local_frame(8, |env| -> Result<()> {
                let orig = env
                    .call_method(
                        &alleles,
                        "get",
                        "(I)Ljava/lang/Object;",
                        &[(n as i32).into()],
                    )?
                    .l()?;

                let normalized = env.byte_array_from_slice(
                    &sequence[(offset - left) as usize..(sequence.len() as i32 - right) as usize],
                )?;

                let allele = env
                    .call_static_method(
                        "htsjdk/variant/variantcontext/Allele",
                        "create",
                        "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
                        &[(&normalized).into(), (n == 0).into()],
                    )?
                    .l()?;

                env.call_method(
                    &map,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&orig).into(), (&allele).into()],
                )?;

                Ok(())
            })?;
        }
        let samples = env.call_method(vc, "getNSamples", "()I", &[])?.i()?;

        let newGenotypes = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[samples.into()],
            )?
            .l()?;

        let genotypes = env
            .call_method(
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[],
            )?
            .l()?;

        let iterator = env
            .call_method(&genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;

        let no_call = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NO_CALL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;

        while env.call_method(&iterator, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(24, |env| -> Result<()> {
                let genotype = env
                    .call_method(&iterator, "next", "()Ljava/lang/Object;", &[])?
                    .l()?;

                let original = env
                    .call_method(&genotype, "getAlleles", "()Ljava/util/List;", &[])?
                    .l()?;

                let iter = env
                    .call_method(&original, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;

                let newAlleles = env.new_object("java/util/ArrayList", "()V", &[])?;

                while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
                    env.with_local_frame(4, |env| -> Result<()> {
                        let a = env
                            .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                            .l()?;

                        let mapped = env
                            .call_method(
                                &map,
                                "getOrDefault",
                                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&a).into(), (&no_call).into()],
                            )?
                            .l()?;

                        env.call_method(
                            &newAlleles,
                            "add",
                            "(Ljava/lang/Object;)Z",
                            &[(&mapped).into()],
                        )?;

                        Ok(())
                    })?;
                }
                let b = env.new_object(
                    "htsjdk/variant/variantcontext/GenotypeBuilder",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)V",
                    &[(&genotype).into()],
                )?;

                env.call_method(
                    &b,
                    "alleles",
                    "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&newAlleles).into()],
                )?;

                let g = env
                    .call_method(
                        &b,
                        "make",
                        "()Lhtsjdk/variant/variantcontext/Genotype;",
                        &[],
                    )?
                    .l()?;

                env.call_method(
                    &newGenotypes,
                    "add",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                    &[(&g).into()],
                )?;

                Ok(())
            })?;
        }
        let builder = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[vc.into()],
        )?;

        for (name, value) in [
            ("start", start.wrapping_sub(left)),
            ("stop", end.wrapping_sub(right)),
        ] {
            env.call_method(
                &builder,
                name,
                "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[i64::from(value).into()],
            )?;
        }
        let values = env
            .call_method(&map, "values", "()Ljava/util/Collection;", &[])?
            .l()?;

        env.call_method(
            &builder,
            "alleles",
            "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&values).into()],
        )?;

        env.call_method(&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&newGenotypes).into()])?;

        return env
            .call_method(
                builder,
                "make",
                "()Lhtsjdk/variant/variantcontext/VariantContext;",
                &[],
            )?
            .l();
    }
}

pub fn addChromosomeCountsToHeader(env: &mut JNIEnv, lines: &JObject) -> Result<()> {
    for key in ["AC", "AN", "AF"] {
        let key = env.new_string(key)?;

        let line = env
            .call_static_method(
                "htsjdk/variant/vcf/VCFStandardHeaderLines",
                "getInfoLine",
                "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                &[(&key).into()],
            )?
            .l()?;

        env.call_method(lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
    }
    Ok(())
}

const ALLELE_SUBSETTING: &str =
    "org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils";

const ASSIGNMENT: &str =
    "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAssignmentMethod";

const ASSIGNMENT_SIG: &str =
    "Lorg/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAssignmentMethod;";

pub(crate) fn hasHetNonRef(env: &mut JNIEnv, genotypes: &JObject) -> Result<bool> {
    let it = env
        .call_method(genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;

    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        let g = env
            .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
            .l()?;

        let het = env.call_method(&g, "isHetNonRef", "()Z", &[])?.z()?;

        env.delete_local_ref(g)?;

        if het {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(crate) fn biallelic_alleles<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    alt: &JObject,
) -> Result<JObject<'j>> {
    let reference = env
        .call_method(
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[],
        )?
        .l()?;

    let array = env.new_object_array(2, "htsjdk/variant/variantcontext/Allele", JObject::null())?;

    env.set_object_array_element(&array, 0, &reference)?;

    env.set_object_array_element(&array, 1, alt)?;

    env.call_static_method(
        "java/util/Arrays",
        "asList",
        "([Ljava/lang/Object;)Ljava/util/List;",
        &[(&array).into()],
    )?
    .l()
}

pub fn splitVariantContextToBiallelics<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimLeft: bool,
    genotypeAssignmentMethod: &JObject,
    keepOriginalChrCounts: bool,
) -> Result<JObject<'j>> {
    non_null(env, vc)?;

    if !env.call_method(vc, "isVariant", "()Z", &[])?.z()? {
        return env
            .call_static_method(
                "java/util/Collections",
                "emptyList",
                "()Ljava/util/List;",
                &[],
            )?
            .l();
    }
    if env.call_method(vc, "isBiallelic", "()Z", &[])?.z()? {
        return env
            .call_static_method(
                "java/util/Collections",
                "singletonList",
                "(Ljava/lang/Object;)Ljava/util/List;",
                &[vc.into()],
            )?
            .l();
    }
    splitMultiallelic(
        env,
        vc,
        trimLeft,
        genotypeAssignmentMethod,
        keepOriginalChrCounts,
    )
}

// Java strings and the pinned HTSJDK builder retain their declared virtual behavior.
struct SplitInfoAttributes {
    owner: WeakRef,
    key_set: JMethodID,
    iterator: JMethodID,
    has_next: JMethodID,
    next_string: JStaticMethodID,
    equals: JMethodID,
    remove: JMethodID,
    counts: [GlobalRef; 3],
}

impl SplitInfoAttributes {
    fn resolve(env: &mut JNIEnv, owner: &JClass) -> Result<Self> {
        let key = |env: &mut JNIEnv, text: &str| -> Result<GlobalRef> {
            env.new_global_ref(env.new_string(text)?)
        };
        Ok(Self {
            owner: env
                .new_weak_ref(owner)?
                .ok_or(Error::NullPtr("LeftAlignAndTrimVariants class"))?,
            key_set: env.get_method_id("java/util/Map", "keySet", "()Ljava/util/Set;")?,
            iterator: env.get_method_id("java/util/Set", "iterator", "()Ljava/util/Iterator;")?,
            has_next: env.get_method_id("java/util/Iterator", "hasNext", "()Z")?,
            next_string: env.get_static_method_id(
                owner,
                "rugatkNextInfoKey",
                "(Ljava/util/Iterator;)Ljava/lang/String;",
            )?,
            equals: env.get_method_id("java/lang/String", "equals", "(Ljava/lang/Object;)Z")?,
            remove: env.get_method_id(
                "htsjdk/variant/variantcontext/VariantContextBuilder",
                "rmAttribute",
                "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            )?,
            counts: [key(env, "AC")?, key(env, "AF")?, key(env, "AN")?],
        })
    }

    fn removeInvalid(
        &self,
        env: &mut JNIEnv,
        owner: &JClass,
        vc: &JObject,
        builder: &JObject,
        drop_annotations: bool,
    ) -> Result<()> {
        let mut line = 1736;
        let result = (|| -> Result<()> {
            let attrs = env
                .call_method(vc, "getAttributes", "()Ljava/util/Map;", &[])?
                .l()?;
            if attrs.is_null() {
                return crate::annotation_trace::null_error(env, "Cannot invoke \"java.util.Map.keySet()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getAttributes()\" is null");
            }
            // The map, set and iterator carry their original Java objects. The enhanced-for
            // adapter performs the original checkcast before the native UTF-16 String.equals dispatch.
            let set = unsafe {
                env.call_method_unchecked(&attrs, self.key_set, ReturnType::Object, &[])
            }?
            .l()?;
            if set.is_null() {
                return crate::annotation_trace::null_error(env, "Cannot invoke \"java.util.Set.iterator()\" because the return value of \"java.util.Map.keySet()\" is null");
            }
            let it =
                unsafe { env.call_method_unchecked(&set, self.iterator, ReturnType::Object, &[]) }?
                    .l()?;
            if it.is_null() {
                return crate::annotation_trace::null_error(
                    env,
                    "Cannot invoke \"java.util.Iterator.hasNext()\" because \"<local10>\" is null",
                );
            }
            while unsafe {
                env.call_method_unchecked(
                    &it,
                    self.has_next,
                    ReturnType::Primitive(Primitive::Boolean),
                    &[],
                )
            }?
            .z()?
            {
                let key = unsafe {
                    env.call_static_method_unchecked(
                        owner,
                        self.next_string,
                        ReturnType::Object,
                        &[JValue::from(&it).as_jni()],
                    )
                }?
                .l()?;
                line = 1737;
                if key.is_null() {
                    return crate::annotation_trace::null_error(
                        env,
                        "Cannot invoke \"String.equals(Object)\" because \"key\" is null",
                    );
                }
                let mut retain = false;
                for count in &self.counts {
                    if unsafe {
                        env.call_method_unchecked(
                            &key,
                            self.equals,
                            ReturnType::Primitive(Primitive::Boolean),
                            &[JValue::from(count.as_obj()).as_jni()],
                        )
                    }?
                    .z()?
                    {
                        retain = true;
                        break;
                    }
                }
                if !retain || drop_annotations {
                    line = 1739;
                    let discarded = unsafe {
                        env.call_method_unchecked(
                            builder,
                            self.remove,
                            ReturnType::Object,
                            &[JValue::from(&key).as_jni()],
                        )
                    }?
                    .l()?;
                    env.delete_local_ref(discarded)?;
                }
                env.delete_local_ref(key)?;
                line = 1736;
            }
            Ok(())
        })();
        if matches!(result, Err(Error::JavaException)) {
            use crate::java_stack_trace::Site;
            const WALKER: &str =
                "org.broadinstitute.hellbender.tools.walkers.variantutils.LeftAlignAndTrimVariants";
            const UTILS: &str =
                "org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils";
            crate::annotation_trace::restore(env, WALKER, "apply", "leftAlignApply", false, |_| {
                vec![
                    Site::new(
                        UTILS,
                        "splitVariantContextToBiallelics",
                        "GATKVariantContextUtils.java",
                        line,
                    ),
                    Site::new(WALKER, "apply", "LeftAlignAndTrimVariants.java", 221),
                ]
            });
        }
        result
    }
}

fn withSplitAttributes<'j>(
    env: &mut JNIEnv<'j>,
    run: impl FnOnce(&mut JNIEnv<'j>, &JClass, &SplitInfoAttributes) -> Result<JObject<'j>>,
) -> Result<JObject<'j>> {
    static FIRST: std::sync::OnceLock<SplitInfoAttributes> = std::sync::OnceLock::new();
    let owner = env.find_class(
        "org/broadinstitute/hellbender/tools/walkers/variantutils/LeftAlignAndTrimVariants",
    )?;
    if let Some(m) = FIRST.get() {
        if m.owner.is_same_object(env, &owner)? {
            return run(env, &owner, m);
        }
    }
    let members = SplitInfoAttributes::resolve(env, &owner)?;
    match FIRST.set(members) {
        Ok(()) => run(env, &owner, FIRST.get().expect("initialized INFO access")),
        Err(m) => run(env, &owner, &m),
    }
}

pub(crate) fn splitMultiallelic<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimLeft: bool,
    genotypeAssignmentMethod: &JObject,
    keepOriginalChrCounts: bool,
) -> Result<JObject<'j>> {
    withSplitAttributes(env, |env, owner, members| {
        splitMultiallelicWithMembers(
            env,
            vc,
            trimLeft,
            genotypeAssignmentMethod,
            keepOriginalChrCounts,
            owner,
            members,
        )
    })
}

fn splitMultiallelicWithMembers<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimLeft: bool,
    genotypeAssignmentMethod: &JObject,
    keepOriginalChrCounts: bool,
    owner: &JClass,
    members: &SplitInfoAttributes,
) -> Result<JObject<'j>> {
    let out = env.new_object("java/util/LinkedList", "()V", &[])?;

    let gs = env
        .call_method(
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[],
        )?
        .l()?;

    let nocall = env
        .get_static_field(ASSIGNMENT, "SET_TO_NO_CALL_NO_ANNOTATIONS", ASSIGNMENT_SIG)?
        .l()?;

    let method = if hasHetNonRef(env, &gs)? {
        &nocall
    } else {
        genotypeAssignmentMethod
    };

    let drop_annotations = env.is_same_object(method, &nocall)?;

    let no_call = env
        .get_static_field(ASSIGNMENT, "SET_TO_NO_CALL", ASSIGNMENT_SIG)?
        .l()?;

    let copy_info = !drop_annotations && !env.is_same_object(method, &no_call)?;

    let alts = env
        .call_method(vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?
        .l()?;

    let it = env
        .call_method(alts, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;

    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(32,|env|->Result<()> {

            let alt=env.call_method(&it,"next","()Ljava/lang/Object;",&[])?.l()?;

            let builder=env.new_object("htsjdk/variant/variantcontext/VariantContextBuilder","(Lhtsjdk/variant/variantcontext/VariantContext;)V",&[vc.into()])?;

            let pair=biallelic_alleles(env,vc,&alt)?;

            env.call_method(&builder,"alleles","(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&pair).into()])?;

            members.removeInvalid(env, owner, vc, &builder, drop_annotations)?;

            if copy_info {

                crate::allele_subsetting_utils::addInfoFieldAnnotations(env,vc,&builder,keepOriginalChrCounts)?;

}
            // GATK calls this virtual accessor again for each alternate allele.
            let genotypes=env.call_method(vc,"getGenotypes","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?;
            let alleles=env.call_method(vc,"getAlleles","()Ljava/util/List;",&[])?.l()?;

            let genotypes=env.call_static_method(ALLELE_SUBSETTING,"subsetAlleles","(Lhtsjdk/variant/variantcontext/GenotypesContext;ILjava/util/List;Ljava/util/List;Lorg/broadinstitute/hellbender/utils/genotyper/GenotypePriorCalculator;Lorg/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAssignmentMethod;)Lhtsjdk/variant/variantcontext/GenotypesContext;",&[(&genotypes).into(),2_i32.into(),(&alleles).into(),(&pair).into(),(&JObject::null()).into(),method.into()])?.l()?;

            env.call_method(&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&genotypes).into()])?;

            let v=env.call_method(&builder,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?;

            let trimmed=trimAlleles(env,&v,trimLeft,true)?;

            env.call_method(&out,"add","(Ljava/lang/Object;)Z",&[(&trimmed).into()])?;

            Ok(())
})?;
    }
    Ok(out)
}

pub fn trimAlleles<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimForward: bool,
    trimReverse: bool,
) -> Result<JObject<'j>> {
    non_null(env, vc)?;

    if env.call_method(vc, "getNAlleles", "()I", &[])?.i()? <= 1 {
        return env.new_local_ref(vc);
    }
    let alleles = env
        .call_method(vc, "getAlleles", "()Ljava/util/List;", &[])?
        .l()?;

    let n = env.call_method(&alleles, "size", "()I", &[])?.i()?;

    let span = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;

    for i in 0..n {
        let a = env
            .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;

        let stop = env.call_method(&a, "length", "()I", &[])?.i()? == 1
            && !env
                .call_method(&a, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?
                .z()?;

        env.delete_local_ref(a)?;

        if stop {
            return env.new_local_ref(vc);
        }
    }
    let mut seqs = Vec::new();

    let mut ranges = Vec::new();

    for i in 0..n {
        env.with_local_frame(8, |env| -> Result<()> {
            let a = env
                .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;

            if !env.call_method(&a, "isSymbolic", "()Z", &[])?.z()?
                && !env
                    .call_method(&a, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?
                    .z()?
            {
                let arr = JByteArray::from(env.call_method(&a, "getBases", "()[B", &[])?.l()?);

                seqs.push(env.convert_byte_array(arr)?);

                ranges.push(0..env.call_method(&a, "length", "()I", &[])?.i()?);
            }
            Ok(())
        })?;
    }
    let (left, right) = crate::alignment_utils::normalizeAlleles(&seqs, &mut ranges, 0, true)
        .map_err(|e| {
            let _ = env.throw_new("java/lang/IllegalArgumentException", e.to_string());

            Error::JavaException
        })?;

    let start_trim = -left;

    let empty = ranges.iter().any(|r| r.is_empty());

    let front = if trimForward {
        start_trim - i32::from(empty && start_trim > 0)
    } else {
        0
    };

    let back = if trimReverse {
        right - i32::from(empty && start_trim == 0)
    } else {
        0
    };

    if front == 0 && back == 0 {
        return env.new_local_ref(vc);
    }
    let changed = env.new_object("java/util/LinkedList", "()V", &[])?;

    let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;

    for i in 0..n {
        env.with_local_frame(12, |env| -> Result<()> {
            let a = env
                .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;

            let dest = if env.call_method(&a, "isSymbolic", "()Z", &[])?.z()?
                || env
                    .call_method(&a, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?
                    .z()?
            {
                env.new_local_ref(&a)?
            } else {
                let bases = env.call_method(&a, "getBases", "()[B", &[])?.l()?;

                let end = env.call_method(&a, "length", "()I", &[])?.i()? - back;

                let bases = env
                    .call_static_method(
                        "java/util/Arrays",
                        "copyOfRange",
                        "([BII)[B",
                        &[(&bases).into(), front.into(), end.into()],
                    )?
                    .l()?;

                let is_ref = env.call_method(&a, "isReference", "()Z", &[])?.z()?;

                env.call_static_method(
                    "htsjdk/variant/variantcontext/Allele",
                    "create",
                    "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
                    &[(&bases).into(), is_ref.into()],
                )?
                .l()?
            };

            env.call_method(&changed, "add", "(Ljava/lang/Object;)Z", &[(&dest).into()])?;

            env.call_method(
                &map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&a).into(), (&dest).into()],
            )?;

            Ok(())
        })?;
    }
    let genotypes = env
        .call_method(
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[],
        )?
        .l()?;

    let genotypes = updateGenotypesWithMappedAlleles(env, &genotypes, &map)?;

    let start = env
        .call_method(vc, "getStart", "()I", &[])?
        .i()?
        .wrapping_add(front);

    let ref_allele = env
        .call_method(&changed, "get", "(I)Ljava/lang/Object;", &[0_i32.into()])?
        .l()?;

    let length = env.call_method(ref_allele, "length", "()I", &[])?.i()?;

    let b = env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )?;

    for (method, v) in [
        ("start", start),
        ("stop", start.wrapping_add(length).wrapping_sub(1)),
    ] {
        env.call_method(
            &b,
            method,
            "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[i64::from(v).into()],
        )?;
    }
    env.call_method(
        &b,
        "alleles",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&changed).into()],
    )?;

    env.call_method(&b,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&genotypes).into()])?;

    env.call_method(
        b,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[],
    )?
    .l()
}

fn updateGenotypesWithMappedAlleles<'j>(
    env: &mut JNIEnv<'j>,
    gs: &JObject,
    map: &JObject,
) -> Result<JObject<'j>> {
    let n = env.call_method(gs, "size", "()I", &[])?.i()?;

    let out = env
        .call_static_method(
            "htsjdk/variant/variantcontext/GenotypesContext",
            "create",
            "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[n.into()],
        )?
        .l()?;

    let it = env
        .call_method(gs, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;

    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(18, |env| -> Result<()> {
            let g = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;

            let old = env
                .call_method(&g, "getAlleles", "()Ljava/util/List;", &[])?
                .l()?;

            let ai = env
                .call_method(old, "iterator", "()Ljava/util/Iterator;", &[])?
                .l()?;

            let changed = env.new_object("java/util/ArrayList", "()V", &[])?;

            while env.call_method(&ai, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(4, |env| -> Result<()> {
                    let a = env
                        .call_method(&ai, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;

                    let remapped = if env
                        .call_method(map, "containsKey", "(Ljava/lang/Object;)Z", &[(&a).into()])?
                        .z()?
                    {
                        env.call_method(
                            map,
                            "get",
                            "(Ljava/lang/Object;)Ljava/lang/Object;",
                            &[(&a).into()],
                        )?
                        .l()?
                    } else {
                        a
                    };

                    env.call_method(
                        &changed,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&remapped).into()],
                    )?;

                    Ok(())
                })?;
            }
            let b = env.new_object(
                "htsjdk/variant/variantcontext/GenotypeBuilder",
                "(Lhtsjdk/variant/variantcontext/Genotype;)V",
                &[(&g).into()],
            )?;

            env.call_method(
                &b,
                "alleles",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&changed).into()],
            )?;

            let dest = env
                .call_method(b, "make", "()Lhtsjdk/variant/variantcontext/Genotype;", &[])?
                .l()?;

            env.call_method(
                &out,
                "add",
                "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                &[(&dest).into()],
            )?;

            Ok(())
        })?;
    }
    Ok(out)
}

pub fn splitSomaticVariantContextToBiallelics<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimLeft: bool,
    header: &JObject,
) -> Result<JObject<'j>> {
    non_null(env, vc)?;

    if !env.call_method(vc, "isVariant", "()Z", &[])?.z()?
        || env.call_method(vc, "isBiallelic", "()Z", &[])?.z()?
    {
        return env
            .call_static_method(
                "java/util/Collections",
                "singletonList",
                "(Ljava/lang/Object;)Ljava/util/List;",
                &[vc.into()],
            )?
            .l();
    }
    splitSomaticMultiallelic(env, vc, trimLeft, header)
}

// The enclosed release calls appear inside splitSomaticVariantContextToBiallelics in the Java source.
// Suppressed exceptions and causes retain the same throwable objects as the pinned library.
fn somaticResult<T>(env: &mut JNIEnv, result: Result<T>, line: i32) -> Result<T> {
    if matches!(result, Err(Error::JavaException)) {
        use crate::java_stack_trace::Site;

        const TOOL: &str =
            "org.broadinstitute.hellbender.tools.walkers.variantutils.LeftAlignAndTrimVariants";

        const UTILS: &str = "org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils";

        crate::annotation_trace::restore(env, TOOL, "apply", "leftAlignApply", false, |_| {
            vec![
                Site::new(
                    UTILS,
                    "splitSomaticVariantContextToBiallelics",
                    "GATKVariantContextUtils.java",
                    line,
                ),
                Site::new(TOOL, "apply", "LeftAlignAndTrimVariants.java", 219),
            ]
        });
    }
    result
}

pub(crate) fn splitSomaticMultiallelic<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    trimLeft: bool,
    header: &JObject,
) -> Result<JObject<'j>> {
    const UTILS: &str = "org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils";

    let results = env.new_object("java/util/LinkedList", "()V", &[])?;

    let special = env.new_object("java/util/ArrayList", "()V", &[])?;

    let filter_key = env.new_string("AS_FilterStatus")?;

    let sb = env.new_string("AS_SB_TABLE")?;

    for value in [&filter_key, &sb] {
        env.call_method(&special, "add", "(Ljava/lang/Object;)Z", &[value.into()])?;
    }
    let attrs = env.call_static_method(UTILS, "splitAttributesIntoPerAlleleLists",
        "(Lhtsjdk/variant/variantcontext/VariantContext;Ljava/util/List;Lhtsjdk/variant/vcf/VCFHeader;)Ljava/util/List;",
        &[vc.into(), (&special).into(), header.into()]);

    let attrs = somaticResult(env, attrs, 1606)?.l()?;

    for (method, line) in [("splitASSBTable", 1607), ("splitASFilters", 1608)] {
        let result = env.call_static_method(
            UTILS,
            method,
            "(Lhtsjdk/variant/variantcontext/VariantContext;Ljava/util/List;)V",
            &[vc.into(), (&attrs).into()],
        );

        somaticResult(env, result, line)?;
    }
    let ai = env
        .call_method(attrs, "listIterator", "()Ljava/util/ListIterator;", &[])?
        .l()?;

    let alts = env
        .call_method(vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?
        .l()?;

    let it = env
        .call_method(alts, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;

    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(40,|env|->Result<()> {

            let alt=env.call_method(&it,"next","()Ljava/lang/Object;",&[])?.l()?;

            let b=env.new_object("htsjdk/variant/variantcontext/VariantContextBuilder","(Lhtsjdk/variant/variantcontext/VariantContext;)V",&[vc.into()])?;

            let pair=biallelic_alleles(env,vc,&alt)?;

            env.call_method(&b,"alleles","(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&pair).into()])?;

            let attrs=env.call_method(&ai,"next","()Ljava/lang/Object;",&[])?.l()?;

            env.call_method(&b,"attributes","(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&attrs).into()])?;

            let filter=env.call_method(&attrs,"get","(Ljava/lang/Object;)Ljava/lang/Object;",&[(&filter_key).into()])?.l()?;

            if !filter.is_null() && !env.call_method(&filter,"isEmpty","()Z",&[])?.z()? {

                let mut apply=true;

                for skip in [".","SITE","PASS"] {
let skip=env.new_string(skip)?;
if env.call_method(&filter,"equals","(Ljava/lang/Object;)Z",&[(&skip).into()])?.z()? {
apply=false;
break;
}
}
                if apply {

                    let decoded=env.call_static_method("org/broadinstitute/hellbender/tools/walkers/annotator/AnnotationUtils","decodeAnyASList","(Ljava/lang/String;)Ljava/util/List;",&[(&filter).into()])?.l()?;

                    let di=env.call_method(decoded,"iterator","()Ljava/util/Iterator;",&[])?.l()?;

                    while env.call_method(&di,"hasNext","()Z",&[])?.z()? {

                        let f=env.call_method(&di,"next","()Ljava/lang/Object;",&[])?.l()?;

                        env.call_method(&b,"filter","(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&f).into()])?;
env.delete_local_ref(f)?;

}
}
}
            let index=env.call_method(vc,"getAlleleIndex","(Lhtsjdk/variant/variantcontext/Allele;)I",&[(&alt).into()])?.i()?;

            let gs=env.call_method(vc,"getGenotypes","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?;

            let indices=env.new_int_array(2)?;
env.set_int_array_region(&indices,0,&[0,index])?;

            let subset=env.call_static_method(ALLELE_SUBSETTING,"subsetSomaticAlleles","(Lhtsjdk/variant/vcf/VCFHeader;Lhtsjdk/variant/variantcontext/GenotypesContext;Ljava/util/List;[I)Lhtsjdk/variant/variantcontext/GenotypesContext;",&[header.into(),(&gs).into(),(&pair).into(),(&indices).into()]);

            let subset=somaticResult(env,subset,1629)?.l()?;

            env.call_method(&b,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&subset).into()])?;

            let split=env.call_method(&b,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?;

            let trimmed=trimAlleles(env,&split,trimLeft,true)?;

            env.call_method(&results,"add","(Ljava/lang/Object;)Z",&[(&trimmed).into()])?;

            Ok(())
})?;
    }
    Ok(results)
}

/// Compare an alternate allele against another site's alleles using the common longer reference.
pub(crate) fn isAlleleInList(
    env: &mut JNIEnv,
    ref1: &JObject,
    alt1: &JObject,
    ref2: &JObject,
    alts2: &JObject,
) -> Result<bool> {
    let equal = |env: &mut JNIEnv, a: &JObject, b: &JObject| -> Result<bool> {
        env.call_method(a, "equals", "(Ljava/lang/Object;)Z", &[b.into()])?
            .z()
    };
    let contains = |env: &mut JNIEnv, allele: &JObject| -> Result<bool> {
        env.call_method(alts2, "contains", "(Ljava/lang/Object;)Z", &[allele.into()])?
            .z()
    };
    if equal(env, ref1, ref2)? {
        return contains(env, alt1);
    }
    let n1 = env.call_method(ref1, "length", "()I", &[])?.i()?;
    let n2 = env.call_method(ref2, "length", "()I", &[])?.i()?;
    if n1 == n2 {
        let s1 = JString::from(
            env.call_method(ref1, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let s2 = JString::from(
            env.call_method(ref2, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let s1: String = env.get_string(&s1)?.into();
        let s2: String = env.get_string(&s2)?.into();
        env.throw_new("java/lang/IllegalStateException",format!("The provided reference alleles do not appear to represent the same position, {s1} vs. {s2}"))?;
        return Err(Error::JavaException);
    }
    let longer = if n1 > n2 { ref1 } else { ref2 };
    let reference = env.call_method(longer, "getBases", "()[B", &[])?.l()?;
    let suffix = env
        .call_static_method(
            "java/util/Arrays",
            "copyOfRange",
            "([BII)[B",
            &[(&reference).into(), n1.min(n2).into(), n1.max(n2).into()],
        )?
        .l()?;
    let span = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let extend = |env: &mut JNIEnv<'_>, allele: &JObject| -> Result<Option<GlobalRef>> {
        if equal(env, allele, &span)? {
            return Ok(Some(env.new_global_ref(allele)?));
        }
        if env.call_method(allele, "isReference", "()Z", &[])?.z()?
            || env.call_method(allele, "isSymbolic", "()Z", &[])?.z()?
        {
            return Ok(None);
        }
        let ext = env
            .call_static_method(
                "htsjdk/variant/variantcontext/Allele",
                "extend",
                "(Lhtsjdk/variant/variantcontext/Allele;[B)Lhtsjdk/variant/variantcontext/Allele;",
                &[allele.into(), (&suffix).into()],
            )?
            .l()?;
        Ok(Some(env.new_global_ref(ext)?))
    };
    if n1 < n2 {
        let a = extend(env, alt1)?;
        let null = JObject::null();
        return contains(env, a.as_ref().map_or(&null, GlobalRef::as_obj));
    }
    let n = env.call_method(alts2, "size", "()I", &[])?.i()?;
    let mut found = false;
    for i in 0..n {
        found |= env.with_local_frame(5, |env| -> Result<bool> {
            let a = env
                .call_method(alts2, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            match extend(env, &a)? {
                Some(v) => equal(env, v.as_obj(), alt1),
                None => Ok(false),
            }
        })?;
    }
    Ok(found)
}

struct MnpReadMethods {
    variant: WeakRef,
    alleles: JMethodID,
    reference: JMethodID,
    length: std::sync::OnceLock<(WeakRef, JMethodID)>,
}

impl MnpReadMethods {
    fn resolve(env: &mut JNIEnv) -> Result<Self> {
        let variant = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;
        Ok(Self {
            variant: env
                .new_weak_ref(&variant)?
                .ok_or(Error::NullPtr("VariantContext class"))?,
            alleles: env.get_method_id(&variant, "getAlleles", "()Ljava/util/List;")?,
            reference: env.get_method_id(
                &variant,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
            )?,
            length: std::sync::OnceLock::new(),
        })
    }

    fn read<'j>(&self, env: &mut JNIEnv<'j>, vc: &JObject) -> Result<Option<(JObject<'j>, i32)>> {
        let Some(class) = self.variant.upgrade_local(env)? else {
            return Ok(None);
        };
        let class = env.auto_local(JClass::from(class));
        if vc.is_null() || !env.is_instance_of(vc, &*class)? {
            return Ok(None);
        }
        // SAFETY: the receiver is a VariantContext from the resolving loader,
        // pinned by the local class above. Both getters are zero-argument
        // virtual calls with object return types, in original order.
        let alleles =
            unsafe { env.call_method_unchecked(vc, self.alleles, ReturnType::Object, &[]) }?.l()?;
        let reference =
            unsafe { env.call_method_unchecked(vc, self.reference, ReturnType::Object, &[]) }?
                .l()?;
        if reference.is_null() {
            return Err(Error::NullPtr("VariantContext.getReference"));
        }
        // Resolve length on the actual reference. A child class loader can
        // resolve the same binary name to a different Allele definition.
        let receiver = env.auto_local(env.get_object_class(&reference)?);
        if self.length.get().is_none() {
            let id = env.get_method_id(&*receiver, "length", "()I")?;
            let owner = env
                .new_weak_ref(&*receiver)?
                .ok_or(Error::NullPtr("reference allele class"))?;
            let _ = self.length.set((owner, id));
        }
        let (owner, id) = self
            .length
            .get()
            .expect("reference length method installed");
        let length = if owner.is_same_object(env, &*receiver)? {
            // SAFETY: the non-null reference has exactly the live class on
            // which length()I was resolved. No arguments, int return type.
            unsafe {
                env.call_method_unchecked(
                    &reference,
                    *id,
                    ReturnType::Primitive(Primitive::Int),
                    &[],
                )
            }?
            .i()?
        } else {
            env.call_method(&reference, "length", "()I", &[])?.i()?
        };
        Ok(Some((alleles, length)))
    }
}

/// GenomicsDBImport rejects unmixed MNPs, treating <NON_REF> as the only
/// symbolic allele that does not make the site mixed.
pub fn isUnmixedMnpIgnoringNonRef(env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
    static FIRST: std::sync::OnceLock<MnpReadMethods> = std::sync::OnceLock::new();
    if FIRST.get().is_none() {
        let _ = FIRST.set(MnpReadMethods::resolve(env)?);
    }
    let methods = FIRST.get().expect("MNP read methods installed");
    let (alleles, length, alternate_loader) = if let Some((list, n)) = methods.read(env, vc)? {
        (list, n, false)
    } else {
        // An independent loader may have a distinct VariantContext definition.
        let alleles = env
            .call_method(vc, "getAlleles", "()Ljava/util/List;", &[])?
            .l()?;
        let reference = env
            .call_method(
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[],
            )?
            .l()?;
        let length = env.call_method(reference, "length", "()I", &[])?.i()?;
        (alleles, length, true)
    };
    if length < 2 {
        return Ok(false);
    }
    let count = env.call_method(&alleles, "size", "()I", &[])?.i()?;
    for i in 0..count {
        let a = env
            .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;
        let a = env.auto_local(a);
        if env.call_method(&a, "isSymbolic", "()Z", &[])?.z()? {
            // Allele.equals uses the defining loader's Allele type. A
            // different loader's NON_REF_ALLELE is not interchangeable.
            let allele = if alternate_loader {
                let owner = env.get_object_class(vc)?;
                let loader = env
                    .call_method(owner, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?
                    .l()?;
                let name = env.new_string("htsjdk.variant.variantcontext.Allele")?;
                JClass::from(
                    env.call_static_method(
                        "java/lang/Class",
                        "forName",
                        "(Ljava/lang/String;ZLjava/lang/ClassLoader;)Ljava/lang/Class;",
                        &[(&name).into(), true.into(), (&loader).into()],
                    )?
                    .l()?,
                )
            } else {
                env.find_class("htsjdk/variant/variantcontext/Allele")?
            };
            let non_ref = env
                .get_static_field(
                    allele,
                    "NON_REF_ALLELE",
                    "Lhtsjdk/variant/variantcontext/Allele;",
                )?
                .l()?;
            if !env
                .call_method(
                    non_ref,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[a.as_ref().into()],
                )?
                .z()?
            {
                return Ok(false);
            }
        } else if env.call_method(&a, "length", "()I", &[])?.i()? != length {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The single-alternate condition is required even for a site containing '*'.
pub fn isSpanningDeletionOnly(
    env: &mut JNIEnv,
    vc: &JObject,
    deletions: &crate::gatk_vcf_constants::SpanningDeletionAlleles,
) -> Result<bool> {
    let alts = env
        .call_method(vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?
        .l()?;
    let alts = env.auto_local(alts);
    if env.call_method(&alts, "size", "()I", &[])?.i()? != 1 {
        return Ok(false);
    }
    let first = env
        .call_method(
            vc,
            "getAlternateAllele",
            "(I)Lhtsjdk/variant/variantcontext/Allele;",
            &[0.into()],
        )?
        .l()?;
    let first = env.auto_local(first);
    deletions.isSpanningDeletion(env, &first)
}

/// The two assignment modes selected by the germline reference-confidence merger.
pub(crate) mod germline {
    use super::{JNIEnv, JObject, Result, WeakRef};
    use crate::instance_method::invoke;
    use std::{
        collections::HashMap,
        sync::{Mutex, OnceLock},
    };

    pub(crate) fn contextMatchesLoc(env: &mut JNIEnv, vc: &JObject, loc: &JObject) -> Result<bool> {
        Ok(loc.is_null()
            || invoke!(env, loc, "getStart", "()I", &[])?.i()?
                == invoke!(env, vc, "getStart", "()I", &[])?.i()?)
    }

    fn inconsistent_reference(
        env: &mut JNIEnv,
        vc: &JObject,
        first: &JObject,
        next: &JObject,
    ) -> Result<()> {
        let contig = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let boxed = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[start.into()],
            )?
            .l()?;
        let values = env.new_object_array(4, "java/lang/Object", JObject::null())?;
        for (i, v) in [&contig, &boxed, first, next].into_iter().enumerate() {
            env.set_object_array_element(&values, i as i32, v)?;
        }
        let fmt=env.new_string("The provided variant file(s) have inconsistent references for the same position(s) at %s:%d, %s vs. %s")?;
        let msg = env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&fmt).into(), (&values).into()],
            )?
            .l()?;
        let error = env.new_object(
            "java/lang/IllegalStateException",
            "(Ljava/lang/String;)V",
            &[(&msg).into()],
        )?;
        env.throw(jni::objects::JThrowable::from(error))?;
        Err(jni::errors::Error::JavaException)
    }

    /// Select the longest aligned reference. Equal-length matches retain the
    /// first HTSJDK object; a different sequence at that length is an error.
    pub(crate) fn determineReferenceAllele<'j>(
        env: &mut JNIEnv<'j>,
        vcs: &JObject,
        matches: impl Fn(&mut JNIEnv, &JObject) -> Result<bool>,
    ) -> Result<JObject<'j>> {
        let it = invoke!(env, vcs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        let mut selected: Option<jni::objects::AutoLocal<'j, JObject<'j>>> = None;
        while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
            let vc = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let vc = env.auto_local(vc);
            if !matches(env, &vc)? {
                continue;
            }
            let allele = invoke!(
                env,
                &*vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[]
            )?
            .l()?;
            let allele = env.auto_local(allele);
            if let Some(first) = &selected {
                let old = invoke!(env, &**first, "length", "()I", &[])?.i()?;
                let new = invoke!(env, &*allele, "length", "()I", &[])?.i()?;
                if old == new
                    && !invoke!(
                        env,
                        &**first,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[(&*allele).into()]
                    )?
                    .z()?
                {
                    inconsistent_reference(env, &vc, first, &allele)?;
                }
                if old >= new {
                    continue;
                }
            }
            selected = Some(allele);
        }
        Ok(match selected {
            Some(v) => v.forget(),
            None => JObject::null(),
        })
    }

    pub(crate) fn noCallAlleles<'j>(env: &mut JNIEnv<'j>, ploidy: i32) -> Result<JObject<'j>> {
        // Reuse the immutable list wherever it is still observable; do not
        // keep a class loader alive or share alleles across class loaders.
        static LISTS: OnceLock<Mutex<HashMap<i32, (WeakRef, WeakRef)>>> = OnceLock::new();
        let no_call = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NO_CALL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let lists = LISTS.get_or_init(Default::default);
        let mut lists = lists.lock().unwrap_or_else(|e| e.into_inner());
        if let Some((owner, list)) = lists.get(&ploidy) {
            if owner.is_same_object(env, &no_call)? {
                if let Some(list) = list.upgrade_local(env)? {
                    return Ok(list);
                }
            }
        }
        let list = match ploidy {
            0 => env.call_static_method(
                "java/util/Collections",
                "emptyList",
                "()Ljava/util/List;",
                &[],
            )?,
            1 => env.call_static_method(
                "java/util/Collections",
                "singletonList",
                "(Ljava/lang/Object;)Ljava/util/List;",
                &[(&no_call).into()],
            )?,
            _ => env.call_static_method(
                "java/util/Collections",
                "nCopies",
                "(ILjava/lang/Object;)Ljava/util/List;",
                &[ploidy.into(), (&no_call).into()],
            )?,
        }
        .l()?;
        if let (Some(owner), Some(value)) = (env.new_weak_ref(&no_call)?, env.new_weak_ref(&list)?)
        {
            lists.insert(ploidy, (owner, value));
        }
        Ok(list)
    }

    // Resolve the JDK copy constructor once per merge. Every genotype
    // receives a new mutable LinkedList, even on a complete match.
    pub(crate) struct AlleleList<'j> {
        class: jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
        copy: jni::objects::JMethodID,
    }
    impl<'j> AlleleList<'j> {
        pub(crate) fn new(env: &mut JNIEnv<'j>) -> Result<Self> {
            let class = env.find_class("java/util/LinkedList")?;
            let copy = env.get_method_id(&class, "<init>", "(Ljava/util/Collection;)V")?;
            Ok(Self {
                class: env.auto_local(class),
                copy,
            })
        }
    }

    pub(crate) fn bestMatchToOriginalGT<'j>(
        env: &mut JNIEnv<'j>,
        targets: &JObject,
        original: &JObject,
        linked: &AlleleList,
    ) -> Result<JObject<'j>> {
        // A full match still requires a distinct LinkedList with the original
        // allele objects in their original (possibly phased) order.
        if invoke!(
            env,
            targets,
            "containsAll",
            "(Ljava/util/Collection;)Z",
            &[original.into()]
        )?
        .z()?
        {
            // SAFETY: the anchored class owns this constructor ID and the
            // input is the List from Genotype.getAlleles().
            return unsafe {
                env.new_object_unchecked(
                    &*linked.class,
                    linked.copy,
                    &[jni::objects::JValue::Object(original).as_jni()],
                )
            };
        }
        let reference = invoke!(env, targets, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
        let best = env.new_object("java/util/LinkedList", "()V", &[])?;
        let it = invoke!(env, original, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let next = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let a = env.auto_local(next);
            let use_original = invoke!(
                env,
                targets,
                "contains",
                "(Ljava/lang/Object;)Z",
                &[(&*a).into()]
            )?
            .z()?
                || invoke!(env, &*a, "isNoCall", "()Z", &[])?.z()?;
            let value = if use_original { &*a } else { &reference };
            invoke!(env, &best, "add", "(Ljava/lang/Object;)Z", &[value.into()])?;
        }
        Ok(best)
    }

    pub(crate) fn set_no_call(env: &mut JNIEnv, builder: &JObject, ploidy: i32) -> Result<()> {
        let calls = noCallAlleles(env, ploidy)?;
        invoke!(
            env,
            builder,
            "alleles",
            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&calls).into()]
        )?;
        Ok(())
    }

    /// Common preamble for non-SET_TO_NO_CALL assignments when GQ is zero.
    pub(crate) fn clearIfNoData(
        env: &mut JNIEnv,
        builder: &JObject,
        original: &JObject,
        ploidy: i32,
    ) -> Result<bool> {
        if invoke!(env, original, "isHomRef", "()Z", &[])?.z()?
            || invoke!(env, original, "isNoCall", "()Z", &[])?.z()?
        {
            set_no_call(env, builder, ploidy)?;
            if invoke!(env, original, "getDP", "()I", &[])?.i()? == 0 {
                for name in ["noPL", "noDP", "noAD", "noGQ", "noAttributes"] {
                    env.call_method(
                        builder,
                        name,
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[],
                    )?;
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub(crate) fn makeGenotypeCall(
        env: &mut JNIEnv,
        ploidy: i32,
        builder: &JObject,
        best_match: bool,
        targets: &JObject,
        view: &crate::genotype_gvcfs_engine::GenotypeView,
        linked: &AlleleList,
    ) -> Result<()> {
        use jni::objects::JIntArray;
        if !best_match {
            return set_no_call(env, builder, ploidy);
        }
        // Both the original FastGenotype and a GenotypeBuilder copy report
        // missing GQ and DP as -1. Zero therefore implies presence.
        let original = view.object();
        if view.quality(env)? == 0 {
            if clearIfNoData(env, builder, original, ploidy)? {
                return Ok(());
            }
            if !invoke!(env, original, "hasPL", "()Z", &[])?.z()? {
                return set_no_call(env, builder, ploidy);
            }
            let pls = JIntArray::from(invoke!(env, original, "getPL", "()[I", &[])?.l()?);
            let mut first = [0];
            env.get_int_array_region(&pls, 0, &mut first)?;
            if first[0] == 0 {
                return set_no_call(env, builder, ploidy);
            }
        }
        let old = view.alleles(env)?;
        let calls = bestMatchToOriginalGT(env, targets, &old, linked)?;
        invoke!(
            env,
            builder,
            "alleles",
            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&calls).into()]
        )?;
        Ok(())
    }
}

/// Project onto a single reference allele, retaining only sample, DP and GQ.
pub fn subsetToRefOnly<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    defaultPloidy: i32,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::{
        instance_method::invoke,
        reference_types::{Failure, HtsResult},
    };
    if defaultPloidy < 1 {
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: defaultPloidy must be >= 1 but got {defaultPloidy}")));
    }
    if vc.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.VariantContext.getGenotypes()\" because \"vc\" is null".into()));
    }
    env.with_local_frame_returning_local(16, |env| {
        let old = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        if invoke!(env, &old, "isEmpty", "()Z", &[])?.z()? {
            return Ok(old);
        }
        let count = invoke!(env, &old, "size", "()I", &[])?.i()?;
        let out = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[count.into()],
            )?
            .l()?;
        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let pair = env.new_object_array(2, "htsjdk/variant/variantcontext/Allele", &reference)?;
        let diploid = env
            .call_static_method(
                "java/util/Arrays",
                "asList",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&pair).into()],
            )?
            .l()?;
        let it = invoke!(env, &old, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let builder = env.find_class("htsjdk/variant/variantcontext/GenotypeBuilder")?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(12, |env| -> HtsResult<()> {
                let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let p = invoke!(env, &g, "getPloidy", "()I", &[])?.i()?;
                let p = if p == 0 { defaultPloidy } else { p };
                let copies;
                let alleles = if p == 2 {
                    &diploid
                } else {
                    copies = env
                        .call_static_method(
                            "java/util/Collections",
                            "nCopies",
                            "(ILjava/lang/Object;)Ljava/util/List;",
                            &[p.into(), (&reference).into()],
                        )?
                        .l()?;
                    &copies
                };
                let sample = invoke!(env, &g, "getSampleName", "()Ljava/lang/String;", &[])?.l()?;
                let gb = env.new_object(
                    &builder,
                    "(Ljava/lang/String;Ljava/util/List;)V",
                    &[(&sample).into(), alleles.into()],
                )?;
                if invoke!(env, &g, "hasDP", "()Z", &[])?.z()? {
                    let dp = invoke!(env, &g, "getDP", "()I", &[])?.i()?;
                    invoke!(
                        env,
                        &gb,
                        "DP",
                        "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[dp.into()]
                    )?;
                }
                if invoke!(env, &g, "hasGQ", "()Z", &[])?.z()? {
                    let gq = invoke!(env, &g, "getGQ", "()I", &[])?.i()?;
                    invoke!(
                        env,
                        &gb,
                        "GQ",
                        "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[gq.into()]
                    )?;
                }
                let item = invoke!(
                    env,
                    &gb,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/Genotype;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    &out,
                    "add",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                    &[(&item).into()]
                )?;
                Ok(())
            })?;
        }
        Ok(out)
    })
}

/// The two-alternate special case tests the first two positions in input order.
pub fn isProperlyPolymorphic(
    env: &mut JNIEnv,
    vc: &JObject,
    deletions: &crate::gatk_vcf_constants::SpanningDeletionAlleles,
) -> Result<bool> {
    use crate::instance_method::invoke;
    if vc.is_null() {
        return Ok(false);
    }
    let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
    let alts = env.auto_local(alts);
    if invoke!(env, &alts, "isEmpty", "()Z", &[])?.z()? {
        return Ok(false);
    }
    let bi = invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()?;
    let first = invoke!(
        env,
        vc,
        "getAlternateAllele",
        "(I)Lhtsjdk/variant/variantcontext/Allele;",
        &[0.into()]
    )?
    .l()?;
    let first = env.auto_local(first);
    let span = deletions.isSpanningDeletion(env, &first)?;
    if bi {
        return Ok(!(span || invoke!(env, vc, "isSymbolic", "()Z", &[])?.z()?));
    }
    if !span {
        return Ok(true);
    }
    let second = invoke!(
        env,
        vc,
        "getAlternateAllele",
        "(I)Lhtsjdk/variant/variantcontext/Allele;",
        &[1.into()]
    )?
    .l()?;
    let second = env.auto_local(second);
    let nonref = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NON_REF_ALLELE",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let nonref = env.auto_local(nonref);
    Ok(!invoke!(
        env,
        &second,
        "equals",
        "(Ljava/lang/Object;)Z",
        &[(&*nonref).into()]
    )?
    .z()?)
}

pub fn reverseTrimAlleles<'j>(env: &mut JNIEnv<'j>, inputVC: &JObject) -> Result<JObject<'j>> {
    trimAlleles(env, inputVC, false, true)
}
/// Tandem-repeat helpers for the VariantContext overload.
pub mod tandem {
    use crate::{instance_method::invoke, reference_types::HtsResult};
    use jni::{
        objects::{JByteArray, JObject},
        JNIEnv,
    };

    pub fn findRepeatedSubstring(bases: &[u8]) -> usize {
        for length in 1..=bases.len() {
            let prefix = &bases[..length];
            // Arrays.copyOfRange pads a short final piece with zero bytes.
            if bases[length..].chunks(length).all(|piece| {
                prefix.starts_with(piece) && prefix[piece.len()..].iter().all(|&b| b == 0)
            }) {
                return length;
            }
        }
        bases.len() + 1
    }

    pub(crate) fn findNumberOfRepetitions(unit: &[u8], bases: &[u8], leading: bool) -> i32 {
        if !leading {
            return bases
                .rchunks_exact(unit.len())
                .take_while(|chunk| *chunk == unit)
                .count() as i32;
        }
        bases
            .chunks_exact(unit.len())
            .take_while(|chunk| *chunk == unit)
            .count() as i32
    }

    pub fn getNumTandemRepeatUnitsForBases(
        reference: &[u8],
        alternate: &[u8],
        remaining: &[u8],
    ) -> ([i32; 2], Vec<u8>) {
        let longer = if alternate.len() > reference.len() {
            alternate
        } else {
            reference
        };
        let size = findRepeatedSubstring(longer);
        let unit = if longer.is_empty() {
            vec![0]
        } else {
            longer[..size].to_vec()
        };
        let existing = findNumberOfRepetitions(&unit, reference, true);
        let counts = [reference, alternate].map(|a| {
            findNumberOfRepetitions(&unit, &[a, remaining].concat(), true).wrapping_sub(existing)
        });
        (counts, unit)
    }

    fn withoutPad(env: &mut JNIEnv, a: &JObject) -> HtsResult<Vec<u8>> {
        env.with_local_frame(4, |env| {
            let bases = invoke!(env, a, "getBases", "()[B", &[])?.l()?;
            let length = invoke!(env, a, "length", "()I", &[])?.i()?;
            let bytes = env
                .call_static_method(
                    "java/util/Arrays",
                    "copyOfRange",
                    "([BII)[B",
                    &[(&bases).into(), 1.into(), length.into()],
                )?
                .l()?;
            Ok(env.convert_byte_array(JByteArray::from(bytes))?)
        })
    }

    pub struct TandemRepeatUnits {
        pub lengths: Vec<i32>,
        pub repeatUnit: Vec<u8>,
    }

    pub fn getNumTandemRepeatUnits(
        env: &mut JNIEnv,
        vc: &JObject,
        remaining: &[u8],
    ) -> HtsResult<Option<TandemRepeatUnits>> {
        env.with_local_frame(8, |env| {
            let reference = invoke!(
                env,
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[]
            )?
            .l()?;
            let alternates =
                invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
            getNumTandemRepeatUnitsForAlleles(env, &reference, &alternates, remaining)
        })
    }

    pub fn getNumTandemRepeatUnitsForAlleles(
        env: &mut JNIEnv,
        reference: &JObject,
        alternates: &JObject,
        remaining: &[u8],
    ) -> HtsResult<Option<TandemRepeatUnits>> {
        let size = invoke!(env, alternates, "size", "()I", &[])?.i()?;
        let refLength = invoke!(env, reference, "length", "()I", &[])?.i()?;
        let mut found = false;
        for i in 0..size {
            let alt = invoke!(env, alternates, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let alt = env.auto_local(alt);
            if invoke!(env, &*alt, "length", "()I", &[])?.i()? != refLength {
                found = true;
                break;
            }
        }
        if !found {
            return Ok(None);
        }
        let reference = withoutPad(env, reference)?;
        let mut lengths = Vec::with_capacity(size as usize + 1);
        let mut repeatUnit = Vec::new();
        for i in 0..size {
            let alt = invoke!(env, alternates, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let alt = env.auto_local(alt);
            let alternate = withoutPad(env, &alt)?;
            let ([r, a], unit) = getNumTandemRepeatUnitsForBases(&reference, &alternate, remaining);
            if r == 0 || a == 0 {
                return Ok(None);
            }
            if lengths.is_empty() {
                lengths.push(r);
            }
            lengths.push(a);
            repeatUnit = unit;
        }
        Ok(Some(TandemRepeatUnits {
            lengths,
            repeatUnit,
        }))
    }
}

/// The GQ is the difference of the two smallest values, including ties.
pub fn calculateGQFromPLs(plValues: &[i32]) -> crate::reference_types::HtsResult<i32> {
    if plValues.len() < 2 {
        return Err(crate::reference_types::Failure(
            3,
            "java.lang.IllegalArgumentException: Array of PL values must contain at least two elements.".into(),
        ));
    }
    let (mut first, mut second) = (plValues[0], plValues[1]);
    if first > second {
        std::mem::swap(&mut first, &mut second);
    }
    for &candidate in &plValues[2..] {
        if candidate < second {
            second = candidate;
            if candidate <= first {
                second = first;
                first = candidate;
            }
        }
    }
    Ok(second.wrapping_sub(first))
}

pub fn isConcreteAlt(env: &mut JNIEnv, a: &JObject) -> Result<bool> {
    use crate::instance_method::invoke;
    if invoke!(env, a, "isReference", "()Z", &[])?.z()?
        || invoke!(env, a, "isSymbolic", "()Z", &[])?.z()?
    {
        return Ok(false);
    }
    let span = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    Ok(!invoke!(env, a, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?.z()?)
}
pub fn genotypeHasConcreteAlt(env: &mut JNIEnv, alleles: &JObject) -> Result<bool> {
    use crate::instance_method::invoke;
    let it = invoke!(env, alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        if isConcreteAlt(env, &a)? {
            return Ok(true);
        }
        env.delete_local_ref(a)?;
    }
    Ok(false)
}

/// Extend alternate alleles to the merged reference without changing encounter order.
#[allow(non_snake_case)]
pub fn createAlleleMapping<'j>(
    env: &mut JNIEnv<'j>,
    refAllele: &JObject,
    inputRef: &JObject,
    inputAlts: &JObject,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::{
        instance_method::invoke,
        reference_types::{text, Failure, HtsResult},
    };
    let merged = invoke!(env, refAllele, "length", "()I", &[])?.i()?;
    let original = invoke!(env, inputRef, "length", "()I", &[])?.i()?;
    if merged < original {
        let a = text(env, inputRef, "toString")?;
        let r = text(env, refAllele, "toString")?;
        return Err(Failure(
            3,
            format!(
                "java.lang.IllegalStateException: BUG: inputRef={a} is longer than refAllele={r}"
            ),
        ));
    }
    let extra = if merged == original {
        None
    } else {
        let bases = invoke!(env, refAllele, "getBases", "()[B", &[])?.l()?;
        let bases = env.auto_local(bases);
        let suffix = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([BII)[B",
                &[(&*bases).into(), original.into(), merged.into()],
            )?
            .l()?;
        Some(env.auto_local(suffix))
    };
    let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let iter = invoke!(env, inputAlts, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let iter = env.auto_local(iter);
    while invoke!(env, &*iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(12,|env|->HtsResult<()>{
            let allele=invoke!(env,&*iter,"next","()Ljava/lang/Object;",&[])?.l()?;
            let extended;
            let mapped=if let Some(suffix)=&extra{
                let class=env.find_class("htsjdk/variant/variantcontext/Allele")?;
                let span=env.get_static_field(&class,"SPAN_DEL","Lhtsjdk/variant/variantcontext/Allele;")?.l()?;
                if isNonSymbolicExtendableAllele(env,&allele,&span)?{
                    extended=env.call_static_method(
                        &class,
                        "extend",
                        "(Lhtsjdk/variant/variantcontext/Allele;[B)Lhtsjdk/variant/variantcontext/Allele;",
                        &[(&allele).into(),(&**suffix).into()]
                    )?.l()?;
                    &extended
                }else if crate::haplotype_event::same(env,&allele,&span)?{&allele}
                else{return Ok(());}
            }else{&allele};
            invoke!(env,&map,"put","(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",&[(&allele).into(),mapped.into()])?;
            Ok(())
        })?;
    }
    Ok(map)
}

#[allow(non_snake_case)]
fn isNonSymbolicExtendableAllele(
    env: &mut JNIEnv,
    allele: &JObject,
    span: &JObject,
) -> crate::reference_types::HtsResult<bool> {
    use crate::instance_method::invoke;
    Ok(!(invoke!(env, allele, "isReference", "()Z", &[])?.z()?
        || invoke!(env, allele, "isSymbolic", "()Z", &[])?.z()?
        || crate::haplotype_event::same(env, allele, span)?))
}

/// HC event specialization of simpleMerge. The input is in source priority
/// order. Event.convertToVariantContext and replaceWithSpanDelVC produce
/// no IDs, qualities, filters or genotypes, so there are no PLs to strip.
pub(crate) fn simpleMerge<'j>(
    env: &mut JNIEnv<'j>,
    vcs: &JObject,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(32, |env| mergeEventContexts(env, vcs))
}

fn mergeEventContexts<'j>(
    env: &mut JNIEnv<'j>,
    vcs: &JObject,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::{
        instance_method::invoke,
        reference_types::{text, HtsResult},
    };
    let first = invoke!(env, vcs, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
    let source = invoke!(env, &first, "getSource", "()Ljava/lang/String;", &[])?.l()?;
    let reference = germline::determineReferenceAllele(env, vcs, |_, _| Ok(true))?;
    let alleles = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
    let attrs = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let inconsistent = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
    let missing = env.new_string(".")?;
    let dp = env.new_string("DP")?;
    let mut depth = 0i32;
    let start = invoke!(env, &first, "getStart", "()I", &[])?.i()?;
    let mut end = invoke!(env, &first, "getEnd", "()I", &[])?.i()?;
    let longest = env.new_local_ref(&first)?;
    let mut longest = env.auto_local(longest);
    let size = invoke!(env, vcs, "size", "()I", &[])?.i()?;
    for i in 0..size {
        let vc = invoke!(env, vcs, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let vc = env.auto_local(vc);
        if start != invoke!(env, &*vc, "getStart", "()I", &[])?.i()? {
            let a = text(env, &first, "toString")?;
            let b = text(env, &vc, "toString")?;
            env.throw_new("java/lang/IllegalStateException",format!("BUG: attempting to merge VariantContexts with different start sites: first={a} second={b}"))?;
            return Err(Error::JavaException.into());
        }
        let stop = invoke!(env, &*vc, "getEnd", "()I", &[])?.i()?;
        if stop > end {
            end = stop;
            let copy = env.new_local_ref(&*vc)?;
            longest = env.auto_local(copy);
        }
        env.with_local_frame(20, |env| -> HtsResult<()> {
            let values = resolveIncompatibleAlleles(env, &reference, &vc)?;
            invoke!(
                env,
                &alleles,
                "addAll",
                "(Ljava/util/Collection;)Z",
                &[(&values).into()]
            )?;
            if invoke!(
                env,
                &*vc,
                "hasAttribute",
                "(Ljava/lang/String;)Z",
                &[(&dp).into()]
            )?
            .z()?
            {
                depth = depth.wrapping_add(
                    invoke!(
                        env,
                        &*vc,
                        "getAttributeAsInt",
                        "(Ljava/lang/String;I)I",
                        &[(&dp).into(), 0.into()]
                    )?
                    .i()?,
                );
            }
            mergeEventAttributes(env, &vc, &attrs, &inconsistent, &missing)?;
            Ok(())
        })?;
    }
    // No genotypes: the only effect of PL incompatibility is to
    // clear stale count attributes. Compare alleles in iteration order.
    if !invoke!(env, &attrs, "isEmpty", "()Z", &[])?.z()? {
        let ordered = env.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[(&alleles).into()],
        )?;
        for i in 0..size {
            let vc = invoke!(env, vcs, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let vc = env.auto_local(vc);
            let a = invoke!(env, &*vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let a = env.auto_local(a);
            if invoke!(env, &*a, "size", "()I", &[])?.i()? != 1
                && !invoke!(
                    env,
                    &ordered,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[(&*a).into()]
                )?
                .z()?
            {
                env.call_static_method("htsjdk/variant/variantcontext/VariantContextUtils","calculateChromosomeCounts","(Lhtsjdk/variant/variantcontext/VariantContext;Ljava/util/Map;Z)Ljava/util/Map;",&[(&*vc).into(),(&attrs).into(),true.into()])?;
                break;
            }
        }
    }
    if depth > 0 {
        let value = env.new_string(depth.to_string())?;
        invoke!(
            env,
            &attrs,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&dp).into(), (&value).into()]
        )?;
    }
    let contig = invoke!(env, &*longest, "getContig", "()Ljava/lang/String;", &[])?.l()?;
    let builder = env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
        &[
            (&source).into(),
            (&contig).into(),
            i64::from(start).into(),
            i64::from(end).into(),
            (&alleles).into(),
        ],
    )?;
    let genotypes = env
        .call_static_method(
            "htsjdk/variant/variantcontext/GenotypesContext",
            "create",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[],
        )?
        .l()?;
    env.call_method(
            &builder, "genotypes",
            "(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&genotypes).into()],
        )?;
    let sorted = env.new_object(
        "java/util/TreeMap",
        "(Ljava/util/Map;)V",
        &[(&attrs).into()],
    )?;
    invoke!(
        env,
        &builder,
        "attributes",
        "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&sorted).into()]
    )?;
    Ok(invoke!(
        env,
        &builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}

fn resolveIncompatibleAlleles<'j>(
    env: &mut JNIEnv<'j>,
    reference: &JObject,
    vc: &JObject,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::instance_method::invoke;
    let original = invoke!(
        env,
        vc,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
        &[]
    )?
    .l()?;
    if invoke!(
        env,
        reference,
        "equals",
        "(Ljava/lang/Object;)Z",
        &[(&original).into()]
    )?
    .z()?
    {
        return Ok(invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?);
    }
    let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
    let map = createAlleleMapping(env, reference, &original, &alts)?;
    invoke!(
        env,
        &map,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&original).into(), reference.into()]
    )?;
    Ok(invoke!(env, &map, "values", "()Ljava/util/Collection;", &[])?.l()?)
}

fn mergeEventAttributes(
    env: &mut JNIEnv,
    vc: &JObject,
    attrs: &JObject,
    inconsistent: &JObject,
    missing: &JObject,
) -> crate::reference_types::HtsResult<()> {
    use crate::{instance_method::invoke, reference_types::HtsResult};
    let map = invoke!(env, vc, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
    if invoke!(env, &map, "isEmpty", "()Z", &[])?.z()? {
        return Ok(());
    }
    let entries = invoke!(env, &map, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
    let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(6, |env| -> HtsResult<()> {
            let pair = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let key = invoke!(env, &pair, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
            let value = invoke!(env, &pair, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
            if invoke!(
                env,
                inconsistent,
                "contains",
                "(Ljava/lang/Object;)Z",
                &[(&key).into()]
            )?
            .z()?
            {
                return Ok(());
            }
            let old = invoke!(
                env,
                attrs,
                "get",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&key).into()]
            )?
            .l()?;
            if old.is_null()
                || invoke!(
                    env,
                    &old,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[missing.into()]
                )?
                .z()?
            {
                invoke!(
                    env,
                    attrs,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into(), (&value).into()]
                )?;
            } else if !invoke!(
                env,
                &old,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&value).into()]
            )?
            .z()?
            {
                invoke!(
                    env,
                    inconsistent,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&key).into()]
                )?;
                invoke!(
                    env,
                    attrs,
                    "remove",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into()]
                )?;
            }
            Ok(())
        })?;
    }
    Ok(())
}

/// USE_PLS_TO_ASSIGN for non-null likelihoods, as used by population priors.
/// The assignment can clear the PLs before the caller adds its PP attribute.
pub(crate) mod use_pls {
    use crate::{
        allele_subsetting_utils::subset::asAlleleList,
        genotypes_cache,
        instance_method::invoke,
        math_utils::maxElementIndex,
        reference_types::{Failure, HtsResult},
    };
    use jni::{
        objects::{JDoubleArray, JObject},
        JNIEnv,
    };

    pub(crate) fn makeGenotypeCall(
        env: &mut JNIEnv,
        ploidy: i32,
        gb: &JObject,
        values: &[f64],
        likelihoods: &JDoubleArray,
        alleles: &JObject,
        original: &JObject,
    ) -> HtsResult<()> {
        const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
        const SUM_GL_THRESH_NOCALL: f64 = -0.1;
        if (invoke!(env, original, "isHomRef", "()Z", &[])?.z()?
            || invoke!(env, original, "isNoCall", "()Z", &[])?.z()?)
            && invoke!(env, original, "hasGQ", "()Z", &[])?.z()?
            && invoke!(env, original, "getGQ", "()I", &[])?.i()? == 0
        {
            super::germline::set_no_call(env, gb, ploidy)?;
            if invoke!(env, original, "hasDP", "()Z", &[])?.z()?
                && invoke!(env, original, "getDP", "()I", &[])?.i()? == 0
            {
                for name in ["noPL", "noDP", "noAD", "noGQ", "noAttributes"] {
                    env.call_method(
                        gb,
                        name,
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[],
                    )?;
                }
                return Ok(());
            }
        }
        let best = maxElementIndex(values)? as i32;
        let counts = genotypes_cache::get(ploidy, best).map_err(|m| Failure(3, m.into()))?;
        let calls = asAlleleList(env, &counts, alleles, ploidy)?;
        let gq = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypeLikelihoods",
                "getGQLog10FromLikelihoods",
                "(I[D)D",
                &[best.into(), likelihoods.into()],
            )?
            .d()?;
        let non_ref = env
            .get_static_field(
                ALLELE,
                "NON_REF_ALLELE",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        if invoke!(
            env,
            &calls,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[(&non_ref).into()]
        )?
        .z()?
        {
            let refs = env.new_object("java/util/ArrayList", "()V", &[])?;
            let it = invoke!(env, alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let a = env.auto_local(a);
                if invoke!(env, &*a, "isReference", "()Z", &[])?.z()? {
                    invoke!(env, &refs, "add", "(Ljava/lang/Object;)Z", &[(&*a).into()])?;
                }
            }
            let reference =
                invoke!(env, &refs, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
            let hom = env
                .call_static_method(
                    "java/util/Collections",
                    "nCopies",
                    "(ILjava/lang/Object;)Ljava/util/List;",
                    &[ploidy.into(), (&reference).into()],
                )?
                .l()?;
            invoke!(
                env,
                gb,
                "alleles",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&hom).into()]
            )?;
            let zeros = env.new_int_array(values.len() as i32)?;
            let builder = invoke!(
                env,
                gb,
                "PL",
                "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&zeros).into()]
            )?
            .l()?;
            invoke!(
                env,
                &builder,
                "log10PError",
                "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[0.0_f64.into()]
            )?;
        } else if best == 0 && gq > SUM_GL_THRESH_NOCALL {
            super::germline::set_no_call(env, gb, ploidy)?;
        } else {
            invoke!(
                env,
                gb,
                "alleles",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&calls).into()]
            )?;
        }
        if invoke!(env, alleles, "size", "()I", &[])?.i()? > 1 {
            invoke!(
                env,
                gb,
                "log10PError",
                "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[gq.into()]
            )?;
        }
        Ok(())
    }
}

/// The USE_POSTERIOR_PROBABILITIES branch of makeGenotypeCall.
pub(crate) mod posterior {
    use crate::{
        allele_subsetting_utils::subset::asAlleleList,
        genotype_prior_calculator::GenotypePriorCalculator,
        instance_method::invoke,
        math_utils::{log10SumLog10, log10SumLog10Pair, log10sumLog10, maxElementIndex},
        reference_types::{Failure, HtsResult},
    };
    use jni::{
        objects::{JDoubleArray, JObject},
        JNIEnv,
    };

    fn getGQLog10FromPosteriors(env: &mut JNIEnv, best: usize, values: &[f64]) -> HtsResult<f64> {
        let sum = match values.len() {
            0 | 1 => return Ok(1.0), // CommonInfo.NO_LOG10_PERROR
            2 => return Ok(values[usize::from(best == 0)]),
            3 => log10SumLog10Pair(env, values[(best + 2) % 3], values[(best + 1) % 3])?,
            _ if best == 0 => log10SumLog10(env, &values[1..])?,
            n if best == n - 1 => log10SumLog10(env, &values[..best])?,
            _ => {
                let left = log10sumLog10(env, &values[..best])?;
                let right = log10sumLog10(env, &values[best + 1..])?;
                log10SumLog10Pair(env, left, right)?
            }
        };
        Ok(env
            .call_static_method(
                "java/lang/Math",
                "min",
                "(DD)D",
                &[0.0_f64.into(), sum.into()],
            )?
            .d()?)
    }

    fn formatGP(env: &mut JNIEnv, gp: f64) -> HtsResult<String> {
        let mut formatted = crate::allele_specific_annotation_data::decimal(env, "%.2f", gp)?;
        if formatted.ends_with('0') {
            formatted.pop();
            if formatted.ends_with('0') {
                formatted.pop();
                formatted.pop();
            }
        }
        Ok(formatted)
    }

    fn attribute(env: &mut JNIEnv, gb: &JObject, key: &str, values: &[f64]) -> HtsResult<()> {
        // Stream.toArray() produces Object[], not String[].
        let array =
            env.new_object_array(values.len() as i32, "java/lang/Object", JObject::null())?;
        for (i, &v) in values.iter().enumerate() {
            let gp = if v == 0.0 { 0.0 } else { v * -10.0 };
            let formatted = formatGP(env, gp)?;
            let item = env.auto_local(env.new_string(formatted)?);
            env.set_object_array_element(&array, i as i32, &item)?;
        }
        let name = env.new_string(key)?;
        invoke!(
            env,
            gb,
            "attribute",
            "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&name).into(), (&array).into()]
        )?;
        Ok(())
    }

    fn ebeAddFailure(line: i32, message: String) -> Failure {
        use crate::java_stack_trace::Site;
        const SUBSET: &str =
            "org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils";
        let mut error = Failure(3, message);
        for frame in [
            Site::new(
                "org.broadinstitute.hellbender.utils.MathUtils",
                "ebeAdd",
                "MathUtils.java",
                line,
            ),
            Site::new(
                "org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils",
                "makeGenotypeCall",
                "GATKVariantContextUtils.java",
                377,
            ),
            Site::new(SUBSET, "subsetAlleles", "AlleleSubsettingUtils.java", 133),
            Site::new(SUBSET, "subsetAlleles", "AlleleSubsettingUtils.java", 48),
        ] {
            error = frame.native(error);
        }
        error
    }

    pub(crate) fn makeGenotypeCall(
        env: &mut JNIEnv,
        ploidy: i32,
        gb: &JObject,
        likelihoods: &JDoubleArray,
        alleles: &JObject,
        gpc: &GenotypePriorCalculator,
    ) -> HtsResult<()> {
        let priors = gpc.getLog10Priors(env, ploidy, alleles)?;
        // MathUtils.ebeAdd checks dimensions before adding in genotype order.
        if likelihoods.is_null() {
            return Err(ebeAddFailure(111, "java.lang.NullPointerException: Cannot read the array length because \"b\" is null".into()));
        }
        let n = env.get_array_length(likelihoods)?;
        if priors.len() != n as usize {
            let exception = env.new_object(
                "org/apache/commons/math3/exception/DimensionMismatchException",
                "(II)V",
                &[(priors.len() as i32).into(), n.into()],
            )?;
            return Err(ebeAddFailure(
                112,
                crate::reference_types::text(env, &exception, "toString")?,
            ));
        }
        let mut posterior = vec![0.0; priors.len()];
        env.get_double_array_region(likelihoods, 0, &mut posterior)?;
        for (p, &prior) in posterior.iter_mut().zip(&priors) {
            *p += prior;
        }
        // scaleLogSpaceArrayForNumericalStability mutates its argument.
        let max = posterior[maxElementIndex(&posterior)?];
        for p in &mut posterior {
            *p -= max;
        }
        attribute(env, gb, "GP", &posterior)?;
        attribute(
            env,
            gb,
            crate::gatk_vcf_constants::GENOTYPE_PRIOR_KEY,
            &priors,
        )?;
        let best = maxElementIndex(&posterior)?;
        // getLog10Priors already validated that the allele list is nonempty.
        let gq = getGQLog10FromPosteriors(env, best, &posterior)?;
        invoke!(
            env,
            gb,
            "log10PError",
            "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[gq.into()]
        )?;
        let counts =
            crate::genotypes_cache::get(ploidy, best as i32).map_err(|e| Failure(3, e.into()))?;
        let calls = asAlleleList(env, &counts, alleles, ploidy)?;
        invoke!(
            env,
            gb,
            "alleles",
            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&calls).into()]
        )?;
        Ok(())
    }
}

pub fn containsInlineIndel(env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
    use crate::instance_method::invoke;
    env.with_local_frame(12, |env| {
        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        containsInlineIndelForAlleles(env, &reference, &alts)
    })
}

pub fn containsInlineIndelForAlleles(
    env: &mut JNIEnv,
    reference: &JObject,
    altAlleles: &JObject,
) -> HtsResult<bool> {
    use crate::instance_method::invoke;
    let refLength = invoke!(env, reference, "length", "()I", &[])?.i()?;
    let iter = invoke!(env, altAlleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let iter = env.auto_local(iter);
    let span = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let span = env.auto_local(span);
    while invoke!(env, &*iter, "hasNext", "()Z", &[])?.z()? {
        let alt = invoke!(env, &*iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let alt = env.auto_local(alt);
        if !invoke!(env, &*alt, "isSymbolic", "()Z", &[])?.z()?
            && !env.is_same_object(&alt, &span)?
            && invoke!(env, &*alt, "length", "()I", &[])?.i()? != refLength
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Keep the original JDK list view of repeated allele references.
pub fn homozygousAlleleList<'j>(
    env: &mut JNIEnv<'j>,
    allele: &JObject,
    ploidy: i32,
) -> crate::reference_types::HtsResult<JObject<'j>> {
    use crate::reference_types::Failure;
    if allele.is_null() {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into()));
    }
    if ploidy < 0 {
        return Err(Failure(3, "java.lang.IllegalArgumentException: ploidy cannot be negative".into()));
    }
    Ok(env
        .call_static_method(
            "java/util/Collections",
            "nCopies",
            "(ILjava/lang/Object;)Ljava/util/List;",
            &[ploidy.into(), allele.into()],
        )?
        .l()?)
}

/// Coordinates of calls on the active contig. Keep the original HTSJDK
/// object so a call at its start is returned by identity.
#[cfg(feature = "jdk-math")]
pub struct VariantContextSpan {
    pub(crate) variant: GlobalRef,
    pub(crate) start: i32,
    end: i32,
}

#[cfg(feature = "jdk-math")]
impl VariantContextSpan {
    pub fn onContig(
        env: &mut JNIEnv,
        calls: &JObject,
        contig: &JString,
    ) -> crate::reference_types::HtsResult<Vec<Self>> {
        use crate::{instance_method::invoke, reference_types::HtsResult};
        let mut spans = Vec::new();
        let it = invoke!(env, calls, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let call = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let name = invoke!(env, &call, "getContig", "()Ljava/lang/String;", &[])?.l()?;
                if invoke!(
                    env,
                    contig,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[(&name).into()]
                )?
                .z()?
                {
                    spans.push(Self {
                        start: invoke!(env, &call, "getStart", "()I", &[])?.i()?,
                        end: invoke!(env, &call, "getEnd", "()I", &[])?.i()?,
                        variant: env.new_global_ref(call)?,
                    });
                }
                Ok(())
            })?;
        }
        Ok(spans)
    }
}

#[cfg(feature = "jdk-math")]
pub fn getOverlappingVariantContext(
    start: i32,
    end: i32,
    maybeOverlapping: &[VariantContextSpan],
) -> Option<&VariantContextSpan> {
    let mut overlaps: Option<&VariantContextSpan> = None;
    for vc in maybeOverlapping {
        if vc.start <= end && vc.end >= start && overlaps.is_none_or(|old| vc.start > old.start) {
            overlaps = Some(vc);
        }
    }
    overlaps
}
