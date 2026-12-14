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
    same_contig: JMethodID,
    start: JMethodID,
    end: JMethodID,
    is_indel: JMethodID,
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


            same_contig: env.get_method_id(
                &vc,
                "contigsMatch",
                "(Lhtsjdk/samtools/util/Locatable;)Z",
            )?,

            start: env.get_method_id(&vc, "getStart", "()I")?,

            end: env.get_method_id(&vc, "getEnd", "()I")?,

            is_indel: env.get_method_id(&vc, "isIndel", "()Z")?,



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
/// Run the declared GATK implementation, including the live JVM stream in its apply frame.
pub fn apply(env: &mut JNIEnv, tool: &JObject, vc: &JObject, reference: &JObject) -> Result<()> {
    // The public launcher selects the overlay and library from one directory. An older
    // overlay can still call the original JNI signature during a rolling installation.
    // Its apply method forwards here, so do not re-enter that method in this case.
    let bindings = env.find_class("org/rugatk/bindings/Annotations")?;
    let split_signature = concat!(
        "(Lorg/broadinstitute/hellbender/tools/walkers/variantutils/LeftAlignAndTrimVariants;",
        "Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/List;"
    );
    if let Err(lookup) = env.get_static_method_id(&bindings, "leftAlignVariants", split_signature) {
        let missing = env.exception_occurred()?;
        if missing.is_null() {
            return Err(lookup);
        }
        env.exception_clear()?;
        if !env.is_instance_of(&missing, "java/lang/NoSuchMethodError")? {
            env.throw(missing)?;
            return Err(lookup);
        }
        return applyLegacyOverlay(env, tool, vc, reference);
    }
    let class = env.find_class(OWNER)?;
    let method = env.get_method_id(
        &class,
        "apply",
        concat!(
            "(Lhtsjdk/variant/variantcontext/VariantContext;",
            "Lorg/broadinstitute/hellbender/engine/ReadsContext;",
            "Lorg/broadinstitute/hellbender/engine/ReferenceContext;",
            "Lorg/broadinstitute/hellbender/engine/FeatureContext;)V"
        ),
    )?;
    let null = JObject::null();
    let args = [vc, &null, reference, &null].map(|v| JValue::from(v).as_jni());
    let raw = env.get_native_interface();
    // Like a direct Rust call to this implementation, bypass overrides on the tool subclass.
    unsafe {
        let call = (**raw)
            .CallNonvirtualVoidMethodA
            .ok_or(Error::NullPtr("CallNonvirtualVoidMethodA"))?;
        call(
            raw,
            tool.as_raw(),
            class.as_raw(),
            method.into_raw(),
            args.as_ptr(),
        );
    }
    if env.exception_check()? {
        Err(Error::JavaException)
    } else {
        Ok(())
    }
}

// Preserve the previous installation's iterator behavior when only its library was upgraded.
fn applyLegacyOverlay(
    env: &mut JNIEnv,
    tool: &JObject,
    vc: &JObject,
    reference: &JObject,
) -> Result<()> {
    let variants = variantsForApply(env, tool, vc)?;
    let it = env
        .call_method(variants, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(32, |env| -> Result<()> {
            let variant = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let lengths = env
                .call_method(&variant, "getIndelLengths", "()Ljava/util/List;", &[])?
                .l()?;
            let mut max = None;
            if !lengths.is_null() {
                let sizes = env
                    .call_method(lengths, "iterator", "()Ljava/util/Iterator;", &[])?
                    .l()?;
                while env.call_method(&sizes, "hasNext", "()Z", &[])?.z()? {
                    let value = env
                        .call_method(&sizes, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    let size = env
                        .call_method(&value, "intValue", "()I", &[])?
                        .i()?
                        .wrapping_abs();
                    env.delete_local_ref(value)?;
                    max = Some(max.map_or(size, |old: i32| old.max(size)));
                }
            }
            writeVariant(env, tool, &variant, reference, max.unwrap_or(0))
        })?;
    }
    Ok(())
}

fn withTraversal<'j, T>(
    env: &mut JNIEnv<'j>,
    tool: &JObject,
    run: impl FnOnce(&mut JNIEnv<'j>, &TraversalMembers) -> Result<T>,
) -> Result<T> {
    static FIRST: std::sync::OnceLock<TraversalMembers> = std::sync::OnceLock::new();
    let actual = env.get_object_class(tool)?;
    if let Some(m) = FIRST.get() {
        if m.owner.is_same_object(env, &actual)? {
            return run(env, m);
        }
    }
    let m = TraversalMembers::resolve(env, tool)?;
    match FIRST.set(m) {
        Ok(()) => run(env, FIRST.get().expect("initialized member cache")),
        Err(m) => run(env, &m),
    }
}

pub fn variantsForApply<'j>(
    env: &mut JNIEnv<'j>,
    tool: &JObject,
    vc: &JObject,
) -> Result<JObject<'j>> {
    withTraversal(env, tool, |env, m| {
        if !env
            .get_field_unchecked(tool, m.split, ReturnType::Primitive(Primitive::Boolean))?
            .z()?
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

        if somatic {
            crate::gatk_variant_context_utils::splitSomaticVariantContextToBiallelics(
                env, vc, false, &argument,
            )
        } else {
            crate::gatk_variant_context_utils::splitVariantContextToBiallelics(
                env, vc, false, &argument, keep,
            )
        }
    })
}

pub fn writeVariant(
    env: &mut JNIEnv,
    tool: &JObject,
    vc: &JObject,
    reference: &JObject,
    max: i32,
) -> Result<()> {
    withTraversal(env, tool, |env, m| {
        writeWithMembers(env, tool, vc, reference, max, m)
    })
}

fn writeWithMembers(
    env: &mut JNIEnv,
    tool: &JObject,
    vc: &JObject,
    reference: &JObject,
    max: i32,
    m: &TraversalMembers,
) -> Result<()> {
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
