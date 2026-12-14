//! GATK 4.7.0.0 LeftAlignAndTrimVariants. HTSJDK owns and writes the live variant records.
#![allow(non_snake_case)]
use crate::{gatk_variant_context_utils::GenotypeMergeType, vcf_utils};

use jni::{
    errors::{Error, Result},
    objects::{
        GlobalRef, JClass, JFieldID, JMethodID, JObject, JStaticMethodID, JValue, JValueOwned,
        WeakRef,
    },
    signature::{Primitive, ReturnType},
    JNIEnv,
};

const OWNER: &str =
    "org/broadinstitute/hellbender/tools/walkers/variantutils/LeftAlignAndTrimVariants";

const VC: &str = "Lhtsjdk/variant/variantcontext/VariantContext;";

const WRITER: &str = "Lhtsjdk/variant/variantcontext/writer/VariantContextWriter;";

const HEADER: &str = "Lhtsjdk/variant/vcf/VCFHeader;";

fn field<'j>(
    env: &mut JNIEnv<'j>,
    tool: &JObject,
    name: &str,
    descriptor: &str,
) -> Result<JValueOwned<'j>> {
    let id = env.get_field_id(OWNER, name, descriptor)?;

    let ty = match descriptor {
        "I" => ReturnType::Primitive(Primitive::Int),
        "Z" => ReturnType::Primitive(Primitive::Boolean),
        _ => ReturnType::Object,
    };

    env.get_field_unchecked(tool, id, ty)
}
fn assign(
    env: &mut JNIEnv,
    tool: &JObject,
    name: &str,
    descriptor: &str,
    value: &JObject,
) -> Result<()> {
    let id = env.get_field_id(OWNER, name, descriptor)?;

    env.set_field_unchecked(tool, id, JValue::Object(value))
}

pub fn onTraversalStart(env: &mut JNIEnv, tool: &JObject) -> Result<()> {
    let input = env
        .call_method(
            tool,
            "getDrivingVariantsFeatureInput",
            "()Lorg/broadinstitute/hellbender/engine/FeatureInput;",
            &[],
        )?
        .l()?;

    let name = env
        .call_method(input, "getName", "()Ljava/lang/String;", &[])?
        .l()?;

    let header = env
        .call_method(
            tool,
            "getHeaderForVariants",
            "()Lhtsjdk/variant/vcf/VCFHeader;",
            &[],
        )?
        .l()?;

    let headers = env
        .call_static_method(
            "java/util/Collections",
            "singletonMap",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
            &[(&name).into(), (&header).into()],
        )?
        .l()?;

    let samples =
        vcf_utils::getSortedSampleSet(env, &headers, Some(GenotypeMergeType::REQUIRE_UNIQUE))?;

    let args=field(env,tool,"referenceArguments","Lorg/broadinstitute/hellbender/cmdline/argumentcollections/ReferenceInputArgumentCollection;")?.l()?;

    let path = env
        .call_method(args, "getReferencePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;

    let lines = createVCFHeaderLineList(env, tool, &headers)?;

    let dict = env
        .call_method(
            tool,
            "getReferenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?;

    let suppress = field(env, tool, "suppressReferencePath", "Z")?.z()?;

    let lines = vcf_utils::updateHeaderContigLines(env, &lines, &path, &dict, suppress)?;

    let output = field(
        env,
        tool,
        "outFile",
        "Lorg/broadinstitute/hellbender/engine/GATKPath;",
    )?
    .l()?;

    let writer=env.call_method(tool,"createVCFWriter","(Lorg/broadinstitute/hellbender/engine/GATKPath;)Lhtsjdk/variant/variantcontext/writer/VariantContextWriter;",&[(&output).into()])?.l()?;

    assign(env, tool, "vcfWriter", WRITER, &writer)?;

    let header = env.new_object(
        "htsjdk/variant/vcf/VCFHeader",
        "(Ljava/util/Set;Ljava/util/Set;)V",
        &[(&lines).into(), (&samples).into()],
    )?;

    assign(env, tool, "vcfHeader", HEADER, &header)?;

    env.call_method(
        writer,
        "writeHeader",
        "(Lhtsjdk/variant/vcf/VCFHeader;)V",
        &[(&header).into()],
    )?;

    Ok(())
}

pub fn createVCFHeaderLineList<'j>(
    env: &mut JNIEnv<'j>,
    tool: &JObject,
    headers: &JObject,
) -> Result<JObject<'j>> {
    let values = env
        .call_method(headers, "values", "()Ljava/util/Collection;", &[])?
        .l()?;

    let lines = env
        .call_static_method(
            "htsjdk/variant/vcf/VCFUtils",
            "smartMergeHeaders",
            "(Ljava/util/Collection;Z)Ljava/util/Set;",
            &[(&values).into(), true.into()],
        )?
        .l()?;

    let defaults = env
        .call_method(
            tool,
            "getDefaultToolVCFHeaderLines",
            "()Ljava/util/Set;",
            &[],
        )?
        .l()?;

    env.call_method(
        &lines,
        "addAll",
        "(Ljava/util/Collection;)Z",
        &[(&defaults).into()],
    )?;

    if field(env, tool, "splitMultiallelics", "Z")?.z()? {
        crate::gatk_variant_context_utils::addChromosomeCountsToHeader(env, &lines)?;
    }
    if field(env, tool, "keepOriginalChrCounts", "Z")?.z()? {
        for key in ["AC_Orig", "AF_Orig", "AN_Orig"] {
            let key = env.new_string(key)?;

            let line = env
                .call_static_method(
                    "org/broadinstitute/hellbender/utils/variant/GATKVCFHeaderLines",
                    "getInfoLine",
                    "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
                    &[(&key).into()],
                )?
                .l()?;

            env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
        }
    }
    Ok(lines)
}

struct GenotypeAttribute {
    class: WeakRef,
    has_attribute: JMethodID,
    key: GlobalRef,
}

impl GenotypeAttribute {
    fn resolve(env: &mut JNIEnv, class: &JClass) -> Result<Self> {
        let key = env
            .call_method(env.new_string("AF")?, "intern", "()Ljava/lang/String;", &[])?
            .l()?;
        Ok(Self {
            class: env
                .new_weak_ref(class)?
                .ok_or(Error::NullPtr("Genotype class"))?,
            has_attribute: env.get_method_id(class, "hasAnyAttribute", "(Ljava/lang/String;)Z")?,
            key: env.new_global_ref(key)?,
        })
    }
    fn test(&self, env: &mut JNIEnv, genotype: &JObject) -> Result<bool> {
        // The caller retains the genotype and checks its concrete class, which keeps the method ID live.
        unsafe {
            env.call_method_unchecked(
                genotype,
                self.has_attribute,
                ReturnType::Primitive(Primitive::Boolean),
                &[JValue::from(self.key.as_obj()).as_jni()],
            )
        }?
        .z()
    }
}

fn atAlleleFraction<T>(
    env: &mut JNIEnv,
    method: &'static str,
    bridge: &str,
    result: Result<T>,
) -> Result<T> {
    if matches!(result, Err(Error::JavaException)) {
        const CLASS: &str =
            "org.broadinstitute.hellbender.tools.walkers.variantutils.LeftAlignAndTrimVariants";
        crate::annotation_trace::restore(env, CLASS, method, bridge, false, |_| {
            vec![crate::java_stack_trace::Site::new(
                CLASS,
                method,
                "LeftAlignAndTrimVariants.java",
                218,
            )]
        });
    }
    result
}

/// The original stream invokes this predicate, including the JDK's erased checkcast before entry.
pub fn genotypeHasAlleleFraction(env: &mut JNIEnv, genotype: &JObject) -> Result<bool> {
    let result = attributeTest(env, genotype);
    atAlleleFraction(env, "lambda$apply$0", "leftAlignHasAF", result)
}

fn attributeTest(env: &mut JNIEnv, genotype: &JObject) -> Result<bool> {
    if genotype.is_null() {
        return crate::annotation_trace::null_error(env,
            "Cannot invoke \"htsjdk.variant.variantcontext.Genotype.hasAnyAttribute(String)\" because \"g\" is null");
    }
    static FIRST: std::sync::OnceLock<GenotypeAttribute> = std::sync::OnceLock::new();
    let class = env.get_object_class(genotype)?;
    if let Some(member) = FIRST.get() {
        if member.class.is_same_object(env, &class)? {
            return member.test(env, genotype);
        }
    }
    let members = GenotypeAttribute::resolve(env, &class)?;
    match FIRST.set(members) {
        Ok(()) => FIRST
            .get()
            .expect("initialized genotype member")
            .test(env, genotype),
        Err(member) => member.test(env, genotype),
    }
}

fn hasAlleleFraction(
    env: &mut JNIEnv,
    vc: &JObject,
    class: &JClass,
    m: &TraversalMembers,
) -> Result<bool> {
    // All calls are virtual on the original declared types. In particular the JDK controls
    // short-circuit evaluation and the source's spliterator, including lazy decoding.
    if vc.is_null() {
        return crate::annotation_trace::null_error(env,
            "Cannot invoke \"htsjdk.variant.variantcontext.VariantContext.getGenotypes()\" because \"vc\" is null");
    }
    let gs =
        unsafe { env.call_method_unchecked(vc, m.get_genotypes, ReturnType::Object, &[]) }?.l()?;
    if gs.is_null() {
        return crate::annotation_trace::null_error(env,
            "Cannot invoke \"htsjdk.variant.variantcontext.GenotypesContext.stream()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotypes()\" is null");
    }
    let stream =
        unsafe { env.call_method_unchecked(&gs, m.stream, ReturnType::Object, &[]) }?.l()?;
    let predicate =
        unsafe { env.call_static_method_unchecked(class, m.predicate, ReturnType::Object, &[]) }?
            .l()?;
    if stream.is_null() {
        return crate::annotation_trace::null_error(env,
            "Cannot invoke \"java.util.stream.Stream.anyMatch(java.util.function.Predicate)\" because the return value of \"htsjdk.variant.variantcontext.GenotypesContext.stream()\" is null");
    }
    unsafe {
        env.call_method_unchecked(
            &stream,
            m.any_match,
            ReturnType::Primitive(Primitive::Boolean),
            &[JValue::from(&predicate).as_jni()],
        )
    }?
    .z()
}

struct TraversalMembers {
    owner: WeakRef,
    split: JFieldID,
    keep: JFieldID,
    max_length: JFieldID,
    last: JFieldID,
    max_leading: JFieldID,
    no_trim: JFieldID,
    writer: JFieldID,
    header: JFieldID,
    lengths: JMethodID,
    same_contig: JMethodID,
    start: JMethodID,
    end: JMethodID,
    is_indel: JMethodID,
    is_variant: JMethodID,
    biallelic: JMethodID,
    add: JMethodID,
    declaring_class: WeakRef,
    get_genotypes: JMethodID,
    stream: JMethodID,
    any_match: JMethodID,
    predicate: JStaticMethodID,
    best_match: JStaticMethodID,
}
impl TraversalMembers {
    fn resolve(env: &mut JNIEnv, tool: &JObject) -> Result<Self> {
        let class = env.find_class(OWNER)?;

        let actual = env.get_object_class(tool)?;

        let vc = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;

        Ok(Self {
            owner: env.new_weak_ref(&actual)?.expect("live traversal class"),
            split: env.get_field_id(&class, "splitMultiallelics", "Z")?,

            keep: env.get_field_id(&class, "keepOriginalChrCounts", "Z")?,

            max_length: env.get_field_id(&class, "maxIndelSize", "I")?,

            last: env.get_field_id(&class, "lastVariant", VC)?,

            max_leading: env.get_field_id(&class, "maxLeadingBases", "I")?,

            no_trim: env.get_field_id(&class, "dontTrimAlleles", "Z")?,

            writer: env.get_field_id(&class, "vcfWriter", WRITER)?,

            header: env.get_field_id(&class, "vcfHeader", HEADER)?,

            lengths: env.get_method_id(&vc, "getIndelLengths", "()Ljava/util/List;")?,

            same_contig: env.get_method_id(
                &vc,
                "contigsMatch",
                "(Lhtsjdk/samtools/util/Locatable;)Z",
            )?,

            start: env.get_method_id(&vc, "getStart", "()I")?,

            end: env.get_method_id(&vc, "getEnd", "()I")?,

            is_indel: env.get_method_id(&vc, "isIndel", "()Z")?,

            is_variant: env.get_method_id(&vc, "isVariant", "()Z")?,

            biallelic: env.get_method_id(&vc, "isBiallelic", "()Z")?,

            add: env.get_method_id(
                "htsjdk/variant/variantcontext/writer/VariantContextWriter",
                "add",
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            )?,

            declaring_class: env.new_weak_ref(&class)?.ok_or(Error::NullPtr(OWNER))?,
            get_genotypes: env.get_method_id(&vc, "getGenotypes", "()Lhtsjdk/variant/variantcontext/GenotypesContext;")?,
            stream: env.get_method_id("htsjdk/variant/variantcontext/GenotypesContext", "stream", "()Ljava/util/stream/Stream;")?,
            any_match: env.get_method_id("java/util/stream/Stream", "anyMatch", "(Ljava/util/function/Predicate;)Z")?,
            predicate: env.get_static_method_id(&class, "rugatkAlleleFractionPredicate", "()Ljava/util/function/Predicate;")?,
            best_match: env.get_static_method_id(&class, "rugatkBestMatch", "()Lorg/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAssignmentMethod;")?,
        })
    }
}
pub fn apply(env: &mut JNIEnv, tool: &JObject, vc: &JObject, reference: &JObject) -> Result<()> {
    static FIRST: std::sync::OnceLock<TraversalMembers> = std::sync::OnceLock::new();

    let actual = env.get_object_class(tool)?;

    if let Some(m) = FIRST.get() {
        if m.owner.is_same_object(env, &actual)? {
            return apply_with_members(env, tool, vc, reference, m);
        }
    }
    let m = TraversalMembers::resolve(env, tool)?;

    match FIRST.set(m) {
        Ok(()) => apply_with_members(
            env,
            tool,
            vc,
            reference,
            FIRST.get().expect("initialized member cache"),
        ),
        Err(m) => apply_with_members(env, tool, vc, reference, &m),
    }
}

fn apply_with_members(
    env: &mut JNIEnv,
    tool: &JObject,
    vc: &JObject,
    reference: &JObject,
    m: &TraversalMembers,
) -> Result<()> {
    if !env
        .get_field_unchecked(tool, m.split, ReturnType::Primitive(Primitive::Boolean))?
        .z()?
    {
        return writeVariant(env, tool, vc, reference, m);
    }
    let declaring = JClass::from(
        m.declaring_class
            .upgrade_local(env)?
            .ok_or(Error::NullPtr(OWNER))?,
    );
    let status = hasAlleleFraction(env, vc, &declaring, m);
    let somatic = atAlleleFraction(env, "apply", "leftAlignApply", status)?;

    let (argument, keep) = if somatic {
        (
            env.get_field_unchecked(tool, m.header, ReturnType::Object)?
                .l()?,
            false,
        )
    } else {
        // The access method executes the original getstatic at its position in apply.
        let method = unsafe {
            env.call_static_method_unchecked(&declaring, m.best_match, ReturnType::Object, &[])
        }?
        .l()?;
        let keep = env
            .get_field_unchecked(tool, m.keep, ReturnType::Primitive(Primitive::Boolean))?
            .z()?;

        (method, keep)
    };

    // Preserve the virtual checks in the two split helpers and consume their singleton directly.
    let variant = unsafe {
        env.call_method_unchecked(
            vc,
            m.is_variant,
            ReturnType::Primitive(Primitive::Boolean),
            &[],
        )
    }?
    .z()?;

    if !variant {
        return if somatic {
            writeVariant(env, tool, vc, reference, m)
        } else {
            Ok(())
        };
    }
    if unsafe {
        env.call_method_unchecked(
            vc,
            m.biallelic,
            ReturnType::Primitive(Primitive::Boolean),
            &[],
        )
    }?
    .z()?
    {
        return writeVariant(env, tool, vc, reference, m);
    }
    let list = if somatic {
        crate::gatk_variant_context_utils::splitSomaticMultiallelic(env, vc, false, &argument)?
    } else {
        crate::gatk_variant_context_utils::splitMultiallelic(env, vc, false, &argument, keep)?
    };

    let it = env
        .call_method(list, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;

    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(32, |env| -> Result<()> {
            let split = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;

            writeVariant(env, tool, &split, reference, m)
        })?;
    }
    Ok(())
}

fn writeVariant(
    env: &mut JNIEnv,
    tool: &JObject,
    vc: &JObject,
    reference: &JObject,
    m: &TraversalMembers,
) -> Result<()> {
    // SAFETY: the Java apply signature supplies a VariantContext; all IDs below are resolved from its declared types.
    let lengths =
        unsafe { env.call_method_unchecked(vc, m.lengths, ReturnType::Object, &[]) }?.l()?;

    let mut max = 0;

    if !lengths.is_null() {
        let it = env
            .call_method(lengths, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;

        let mut observed = None;

        while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
            let n = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;

            let length = env
                .call_method(&n, "intValue", "()I", &[])?
                .i()?
                .wrapping_abs();

            env.delete_local_ref(n)?;

            observed = Some(observed.map_or(length, |v: i32| v.max(length)));
        }
        max = observed.unwrap_or(0);
    }
    let variant = if max
        > env
            .get_field_unchecked(tool, m.max_length, ReturnType::Primitive(Primitive::Int))?
            .i()?
    {
        let logger = field(env, tool, "logger", "Lorg/apache/logging/log4j/Logger;")?.l()?;

        let msg = env.new_string(
            "%s (%d) at position %s:%d; skipping that record. Set --max-indel-length >= %d",
        )?;

        let args = env.new_object_array(5, "java/lang/Object", JObject::null())?;

        let desc = env.new_string("Indel is too long")?;

        let n = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[max.into()],
            )?
            .l()?;

        let contig = env
            .call_method(vc, "getContig", "()Ljava/lang/String;", &[])?
            .l()?;

        let start = unsafe {
            env.call_method_unchecked(vc, m.start, ReturnType::Primitive(Primitive::Int), &[])
        }?
        .i()?;

        let pos = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[start.into()],
            )?
            .l()?;

        for (i, v) in [desc.as_ref(), &n, &contig, &pos, &n]
            .into_iter()
            .enumerate()
        {
            env.set_object_array_element(&args, i as i32, v)?;
        }
        let text = env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&msg).into(), (&args).into()],
            )?
            .l()?;

        env.call_method(logger, "info", "(Ljava/lang/String;)V", &[(&text).into()])?;

        env.new_local_ref(vc)?
    } else {
        let last = env
            .get_field_unchecked(tool, m.last, ReturnType::Object)?
            .l()?;

        let distance = if !last.is_null()
            && unsafe {
                env.call_method_unchecked(
                    vc,
                    m.same_contig,
                    ReturnType::Primitive(Primitive::Boolean),
                    &[JValue::from(&last).as_jni()],
                )
            }?
            .z()?
        {
            unsafe {
                env.call_method_unchecked(vc, m.start, ReturnType::Primitive(Primitive::Int), &[])
            }?
            .i()?
            .wrapping_sub(
                unsafe {
                    env.call_method_unchecked(
                        &last,
                        m.end,
                        ReturnType::Primitive(Primitive::Int),
                        &[],
                    )
                }?
                .i()?,
            )
        } else {
            i32::MAX
        };

        let maxLeading = env
            .get_field_unchecked(tool, m.max_leading, ReturnType::Primitive(Primitive::Int))?
            .i()?
            .min(distance.wrapping_sub(1));

        let trim = !env
            .get_field_unchecked(tool, m.no_trim, ReturnType::Primitive(Primitive::Boolean))?
            .z()?;

        let is_indel = unsafe {
            env.call_method_unchecked(
                vc,
                m.is_indel,
                ReturnType::Primitive(Primitive::Boolean),
                &[],
            )
        }?
        .z()?;

        if !is_indel || maxLeading <= 0 {
            env.new_local_ref(vc)?
        } else {
            let vc = env.new_local_ref(vc)?;

            crate::gatk_variant_context_utils::leftAlignAndTrimIndel(
                env, &vc, reference, maxLeading, trim,
            )?
        }
    };

    env.set_field_unchecked(tool, m.last, (&variant).into())?;

    let writer = env
        .get_field_unchecked(tool, m.writer, ReturnType::Object)?
        .l()?;

    unsafe {
        env.call_method_unchecked(
            writer,
            m.add,
            ReturnType::Primitive(Primitive::Void),
            &[JValue::from(&variant).as_jni()],
        )
    }?;

    Ok(())
}

pub fn requiresReference() -> bool {
    true
}
pub fn onTraversalSuccess<'j>(env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
    env.call_method(
        env.new_string("SUCCESS")?,
        "intern",
        "()Ljava/lang/String;",
        &[],
    )?
    .l()
}
pub fn closeTool(env: &mut JNIEnv, tool: &JObject) -> Result<()> {
    let writer = field(env, tool, "vcfWriter", WRITER)?.l()?;

    if !writer.is_null() {
        env.call_method(writer, "close", "()V", &[])?;
    }
    Ok(())
}
