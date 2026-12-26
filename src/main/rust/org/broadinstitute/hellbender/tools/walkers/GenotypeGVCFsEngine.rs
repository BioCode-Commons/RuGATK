//! VCF header setup, genotype cleanup and pre-annotation masking in GATK 4.7.0.0's GenotypeGVCFsEngine.
#![allow(non_snake_case)]

use crate::annotation_values::{for_each_genotype_iterator, put, string_key};
use crate::gatk_vcf_constants::{
    HAPLOTYPE_CALLER_PHASING_GT_KEY, MIN_DP_FORMAT_KEY, REFERENCE_GENOTYPE_QUALITY,
    STRAND_BIAS_BY_SAMPLE_KEY,
};
use crate::instance_method::invoke;
use jni::{
    errors::{Error, Result},
    objects::JObject,
    JNIEnv,
};

const BUILDER: &str = "htsjdk/variant/variantcontext/GenotypeBuilder";
use crate::genotype_gvcfs::PHASED_HOM_VAR_STRING;
use crate::java_stack_trace::AtJavaSite;

pub fn parseInt(env: &mut JNIEnv, attribute: &JObject) -> Result<i32> {
    parse_int_bound(env, attribute, None)
}

fn parse_int_bound(
    env: &mut JNIEnv,
    attribute: &JObject,
    calls: Option<&ReferenceCalls>,
) -> Result<i32> {
    if !attribute.is_null() {
        let is_string = match calls {
            Some(c) => env.is_instance_of(attribute, &c.string)?,
            None => env.is_instance_of(attribute, "java/lang/String")?,
        };
        if is_string {
            if let Some(c) = calls {
                // SAFETY: this exact Integer class keeps parseInt(String)int live,
                // and the attribute above has passed the JDK String type check.
                return unsafe {
                    env.call_static_method_unchecked(
                        &c.integer,
                        c.parse,
                        jni::signature::ReturnType::Primitive(jni::signature::Primitive::Int),
                        &[jni::objects::JValue::Object(attribute).as_jni()],
                    )?
                    .i()
                };
            }
            return env
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[attribute.into()],
                )?
                .i();
        }
        let is_number = match calls {
            Some(c) => env.is_instance_of(attribute, &c.number)?,
            None => env.is_instance_of(attribute, "java/lang/Number")?,
        };
        if is_number {
            return invoke!(env, attribute, "intValue", "()I", &[])?.i();
        }
    }
    env.throw_new(
        "java/lang/IllegalArgumentException",
        "Expected a Number or a String but found something else.",
    )?;
    Err(Error::JavaException)
}

pub(crate) fn builder<'a>(env: &mut JNIEnv<'a>, old: &JObject) -> Result<JObject<'a>> {
    env.new_object(
        BUILDER,
        "(Lhtsjdk/variant/variantcontext/Genotype;)V",
        &[old.into()],
    )
}

pub(crate) fn make<'a>(env: &mut JNIEnv<'a>, builder: &JObject) -> Result<JObject<'a>> {
    invoke!(
        env,
        builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/Genotype;",
        &[]
    )?
    .l()
}

// While cleaning one VariantContext all genotypes use the same JDK calls.
// Retain only their class handles, IDs and the original interned RGQ key.
// Each allele list and each boxed value still comes from the JDK.
struct ReferenceCalls<'j> {
    collections: jni::objects::JClass<'j>,
    copies: jni::objects::JStaticMethodID,
    integer: jni::objects::JClass<'j>,
    value_of: jni::objects::JStaticMethodID,
    parse: jni::objects::JStaticMethodID,
    string: jni::objects::JClass<'j>,
    number: jni::objects::JClass<'j>,
    rgq: JObject<'j>,
}

impl<'j> ReferenceCalls<'j> {
    fn resolve(env: &mut JNIEnv<'j>) -> Result<Self> {
        let collections = env.find_class("java/util/Collections")?;
        let copies = env.get_static_method_id(
            &collections,
            "nCopies",
            "(ILjava/lang/Object;)Ljava/util/List;",
        )?;
        let integer = env.find_class("java/lang/Integer")?;
        let value_of = env.get_static_method_id(&integer, "valueOf", "(I)Ljava/lang/Integer;")?;
        let rgq = string_key(env, REFERENCE_GENOTYPE_QUALITY)?;
        let string = env.find_class("java/lang/String")?;
        let number = env.find_class("java/lang/Number")?;
        let parse = env.get_static_method_id(&integer, "parseInt", "(Ljava/lang/String;)I")?;
        Ok(Self {
            collections,
            copies,
            integer,
            value_of,
            parse,
            string,
            number,
            rgq,
        })
    }
    fn box_gq<'a>(&self, env: &mut JNIEnv<'a>, gq: i32) -> Result<JObject<'a>> {
        // SAFETY: the anchored Integer.valueOf(I)Integer method receives one int.
        unsafe {
            env.call_static_method_unchecked(
                &self.integer,
                self.value_of,
                jni::signature::ReturnType::Object,
                &[jni::objects::JValue::Int(gq).as_jni()],
            )?
            .l()
        }
    }
    fn put_rgq(&self, env: &mut JNIEnv, attrs: &JObject, gq: i32) -> Result<()> {
        let boxed = self.box_gq(env, gq)?;
        invoke!(
            env,
            attrs,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&self.rgq).into(), (&boxed).into()]
        )?;
        Ok(())
    }
}

pub(crate) fn set_alleles(
    env: &mut JNIEnv,
    builder: &JObject,
    old: &JObject,
    reference: Option<&JObject>,
) -> Result<()> {
    set_alleles_bound(env, builder, old, reference, None)
}

fn set_alleles_bound(
    env: &mut JNIEnv,
    builder: &JObject,
    old: &JObject,
    reference: Option<&JObject>,
    calls: Option<&ReferenceCalls>,
) -> Result<()> {
    let ploidy = invoke!(env, old, "getPloidy", "()I", &[])?.i()?;
    let allele = match reference {
        Some(vc) => invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[],
        )?
        .l()?,
        None => env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NO_CALL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?,
    };
    let args = [
        jni::objects::JValue::Int(ploidy),
        jni::objects::JValue::Object(&allele),
    ];
    let copies = match calls {
        Some(methods) => {
            // SAFETY: the live Collections class owns nCopies(int,Object)List.
            // The two arguments above are the ploidy and the selected allele.
            unsafe {
                env.call_static_method_unchecked(
                    &methods.collections,
                    methods.copies,
                    jni::signature::ReturnType::Object,
                    &args.map(|v| v.as_jni()),
                )?
                .l()?
            }
        }
        None => env
            .call_static_method(
                "java/util/Collections",
                "nCopies",
                "(ILjava/lang/Object;)Ljava/util/List;",
                &args,
            )?
            .l()?,
    };
    invoke!(
        env,
        builder,
        "alleles",
        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[(&copies).into()],
    )?;
    Ok(())
}

// Bound local references per sample. An unchanged genotype must be added by
// identity, not reconstructed, when only annotation exclusions are applied.
fn transform<'a>(
    env: &mut JNIEnv<'a>,
    genotypes: &JObject,
    list: JObject<'a>,
    mut visit: impl for<'j> FnMut(&mut JNIEnv<'j>, &JObject) -> Result<Option<JObject<'j>>>,
) -> Result<JObject<'a>> {
    let iter = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    for_each_genotype_iterator(env, &iter, |env, old| {
        env.with_local_frame(64, |env| -> Result<()> {
            let updated = visit(env, old)?;
            let value = updated.as_ref().unwrap_or(old);
            invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[value.into()])?;
            Ok(())
        })?;
        Ok(true)
    })?;
    Ok(list)
}

pub fn cleanupGenotypeAnnotations<'a>(
    env: &mut JNIEnv<'a>,
    vc: &JObject,
    createRefGTs: bool,
    keepSB: bool,
) -> Result<JObject<'a>> {
    cleanup_genotypes(env, vc, createRefGTs, keepSB, false)
}

fn cleanup_genotypes<'a>(
    env: &mut JNIEnv<'a>,
    vc: &JObject,
    createRefGTs: bool,
    keepSB: bool,
    single_reference: bool,
) -> Result<JObject<'a>> {
    let oldGTs = invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[],
    )?
    .l()?;
    let size = invoke!(env, &oldGTs, "size", "()I", &[])?.i()?;
    let list = env.new_object("java/util/ArrayList", "(I)V", &[size.into()])?;
    let min_dp = string_key(env, MIN_DP_FORMAT_KEY)?;
    let sb = string_key(env, STRAND_BIAS_BY_SAMPLE_KEY)?;
    let pgt = string_key(env, HAPLOTYPE_CALLER_PHASING_GT_KEY)?;
    // The parent JNI frame keeps these classes live for all sample frames.
    let map = env.find_class("java/util/HashMap")?;
    let copy_attrs = env.get_method_id(&map, "<init>", "(Ljava/util/Map;)V")?;
    let genotype_builder = env.find_class(BUILDER)?;
    let copy_gt = env.get_method_id(
        &genotype_builder,
        "<init>",
        "(Lhtsjdk/variant/variantcontext/Genotype;)V",
    )?;
    let calls = if createRefGTs {
        Some(ReferenceCalls::resolve(env)?)
    } else {
        None
    };
    // nCopies is immutable. Its contents are shared only by diploid calls
    // to the same REF object, within this single VariantContext.
    let ref_pair = if let Some(c) = calls.as_ref().filter(|_| single_reference && size > 0) {
        let reference = invoke!(
            env, vc, "getReference", "()Lhtsjdk/variant/variantcontext/Allele;", &[]
        )?.l()?;
        // SAFETY: resolve() binds nCopies(int,Object) to Collections.
        unsafe {
            env.call_static_method_unchecked(
                &c.collections,
                c.copies,
                jni::signature::ReturnType::Object,
                &[jni::objects::JValue::Int(2).as_jni(),
                  jni::objects::JValue::Object(&reference).as_jni()],
            )?.l()?
        }
    } else {
        JObject::null()
    };
    transform(env, &oldGTs, list, |env, old| {
        let extended = invoke!(env, old, "getExtendedAttributes", "()Ljava/util/Map;", &[])?.l()?;
        let sample = GenotypeView::new(env, old)?;
        // A sole MIN_DP replaces DP. There is no SB or PGT to edit and
        // no alternate allele requiring an AD array. Add RGQ directly
        // to this sample's builder instead of copying an intermediate map.
        let mut parsed_depth = None;
        if let Some(c) = calls.as_ref().filter(|_| !ref_pair.is_null() && sample.fast()) {
            if sample.ploidy(env)? == 2 && invoke!(env, &extended, "size", "()I", &[])?.i()? == 1 {
                let minimum = invoke!(env, old, "getExtendedAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;", &[(&min_dp).into()])?.l()?;
                if !minimum.is_null() {
                    let depth = parse_int_bound(env, &minimum, Some(c))?;
                    let quality = if depth > 0 { sample.quality(env)? } else { -1 };
                    if quality > 0 {
                        // SAFETY: copy_gt is the anchored Genotype copy constructor.
                        let b = unsafe {
                            env.new_object_unchecked(&genotype_builder, copy_gt,
                                &[jni::objects::JValue::Object(old).as_jni()])?
                        };
                        let boxed = c.box_gq(env, quality)?;
                        invoke!(env, &b, "DP", "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[depth.into()])?;
                        invoke!(env, &b, "alleles", "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[(&ref_pair).into()])?;
                        invoke!(env, &b, "noGQ", "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[])?;
                        invoke!(env, &b, "noPL", "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[])?;
                        invoke!(env, &b, "noAttributes", "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[])?;
                        invoke!(env, &b, "attribute", "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&c.rgq).into(), (&boxed).into()])?;
                        return make(env, &b).map(Some);
                    }
                    parsed_depth = Some(depth);
                }
            }
        }
        // SAFETY: both constructor IDs belong to their live class objects.
        // getExtendedAttributes() returns Map, and old is a Genotype from oldGTs.
        let attrs = unsafe {
            env.new_object_unchecked(
                &map,
                copy_attrs,
                &[jni::objects::JValue::Object(&extended).as_jni()],
            )?
        };
        let builder = unsafe {
            env.new_object_unchecked(
                &genotype_builder,
                copy_gt,
                &[jni::objects::JValue::Object(old).as_jni()],
            )?
        };
        // HTSJDK's final FastGenotype stores immutable DP and GQ. Its inherited
        // presence tests read the same fields and compare them with -1. Other
        // classes can override the tests and the repeated getters separately.
        let mut depth = if let Some(depth) = parsed_depth {
            depth
        } else if sample.fast() {
            match sample.depth(env)? {
                -1 => 0,
                dp => dp,
            }
        } else if invoke!(env, old, "hasDP", "()Z", &[])?.z()? {
            invoke!(env, old, "getDP", "()I", &[])?.i()?
        } else {
            0
        };
        if parsed_depth.is_some() || invoke!(
            env,
            old,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&min_dp).into()],
        )?
        .z()?
        {
            if parsed_depth.is_none() {
                let value = invoke!(
                    env,
                    old,
                    "getAnyAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[(&min_dp).into()],
                )?.l()?;
                depth = parse_int_bound(env, &value, calls.as_ref())?;
            }
            invoke!(
                env,
                &builder,
                "DP",
                "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[depth.into()],
            )?;
            invoke!(
                env,
                &attrs,
                "remove",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&min_dp).into()],
            )?;
        }
        if !keepSB {
            invoke!(
                env,
                &attrs,
                "remove",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&sb).into()],
            )?;
        }
        if invoke!(env, old, "isHomVar", "()Z", &[])?.z()?
            && invoke!(
                env,
                old,
                "hasExtendedAttribute",
                "(Ljava/lang/String;)Z",
                &[(&pgt).into()],
            )?
            .z()?
        {
            let phased = string_key(env, PHASED_HOM_VAR_STRING)?;
            put(env, &attrs, HAPLOTYPE_CALLER_PHASING_GT_KEY, &phased)?;
        }
        if !invoke!(env, old, "hasAD", "()Z", &[])?.z()?
            && invoke!(env, vc, "isVariant", "()Z", &[])?.z()?
            && depth > 0
        {
            let n = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?;
            let ad = env.new_int_array(n)?;
            env.set_int_array_region(&ad, 0, &[depth])?;
            invoke!(
                env,
                &builder,
                "AD",
                "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&ad).into()],
            )?;
        }
        if let Some(calls) = &calls {
            let quality = if depth <= 0 {
                None
            } else if sample.fast() {
                let value = sample.quality(env)?;
                (value != -1).then_some(value)
            } else if invoke!(env, old, "hasGQ", "()Z", &[])?.z()? {
                Some(invoke!(env, old, "getGQ", "()I", &[])?.i()?)
            } else {
                None
            };
            if let Some(value) = quality {
                let confident = value > 0;
                set_alleles_bound(env, &builder, old, confident.then_some(vc), Some(calls))?;
                invoke!(
                    env,
                    &builder,
                    "noGQ",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?;
                let gq = if sample.fast() {
                    value
                } else {
                    invoke!(env, old, "getGQ", "()I", &[])?.i()?
                };
                calls.put_rgq(env, &attrs, gq)?;
            } else {
                set_alleles_bound(env, &builder, old, None, Some(calls))?;
                let cleared = invoke!(
                    env,
                    &builder,
                    "noGQ",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    cleared,
                    "noDP",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?;
            }
            invoke!(
                env,
                &builder,
                "noPL",
                "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[]
            )?;
        }
        let cleared = invoke!(
            env,
            &builder,
            "noAttributes",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[],
        )?
        .l()?;
        let final_builder = invoke!(
            env,
            cleared,
            "attributes",
            "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&attrs).into()],
        )?
        .l()?;
        make(env, &final_builder).map(Some)
    })
}

// The reference-confidence merger checks every sample, even at loci that
// never become output records. Resolve getter IDs once per defining class.
#[derive(Clone, Copy)]
struct GenotypeMethods {
    fast_genotype: bool,
    ploidy: jni::objects::JMethodID,
    pl: jni::objects::JMethodID,
    ad: jni::objects::JMethodID,
    alleles: jni::objects::JMethodID,
    non_informative: jni::objects::JMethodID,
    hom_ref: jni::objects::JMethodID,
    no_call: jni::objects::JMethodID,
    has_dp: jni::objects::JMethodID,
    dp: jni::objects::JMethodID,
    has_gq: jni::objects::JMethodID,
    gq: jni::objects::JMethodID,
}

impl GenotypeMethods {
    fn resolve(env: &mut JNIEnv, genotype: &JObject) -> Result<Self> {
        use jni::objects::WeakRef;
        use std::sync::OnceLock;
        static FIRST: OnceLock<(WeakRef, GenotypeMethods)> = OnceLock::new();

        // Class identity includes the class loader. The receiver's local
        // reference keeps its class live through all calls using these IDs.
        let class = env.auto_local(env.get_object_class(genotype)?);
        if let Some((owner, ids)) = FIRST.get() {
            if owner.is_same_object(env, &*class)? {
                return Ok(*ids);
            }
        }
        let fast = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
        let fast = env.auto_local(fast);
        let ids = Self {
            fast_genotype: env.is_same_object(&*class, &*fast)?,
            ploidy: env.get_method_id(&*class, "getPloidy", "()I")?,
            pl: env.get_method_id(&*class, "getPL", "()[I")?,
            ad: env.get_method_id(&*class, "getAD", "()[I")?,
            alleles: env.get_method_id(&*class, "getAlleles", "()Ljava/util/List;")?,
            non_informative: env.get_method_id(&*class, "isNonInformative", "()Z")?,
            hom_ref: env.get_method_id(&*class, "isHomRef", "()Z")?,
            no_call: env.get_method_id(&*class, "isNoCall", "()Z")?,
            has_dp: env.get_method_id(&*class, "hasDP", "()Z")?,
            dp: env.get_method_id(&*class, "getDP", "()I")?,
            has_gq: env.get_method_id(&*class, "hasGQ", "()Z")?,
            gq: env.get_method_id(&*class, "getGQ", "()I")?,
        };
        if FIRST.get().is_none() {
            if let Some(owner) = env.new_weak_ref(&*class)? {
                let _ = FIRST.set((owner, ids));
            }
        }
        Ok(ids)
    }
}

/// Binds one live genotype to its exact class. Only method IDs are shared;
/// all getters still dispatch in order, including virtual calls on subclasses.
pub(crate) struct GenotypeView<'g, 'j> {
    genotype: &'g JObject<'j>,
    methods: GenotypeMethods,
}
impl<'g, 'j> GenotypeView<'g, 'j> {
    pub(crate) fn new(env: &mut JNIEnv, genotype: &'g JObject<'j>) -> Result<Self> {
        Ok(Self {
            genotype,
            methods: GenotypeMethods::resolve(env, genotype)?,
        })
    }
    pub(crate) fn object(&self) -> &'g JObject<'j> {
        self.genotype
    }
    pub(crate) fn fast(&self) -> bool {
        self.methods.fast_genotype
    }
    pub(crate) fn is_hom_ref(&self, env: &mut JNIEnv) -> Result<bool> {
        use jni::signature::{Primitive, ReturnType};
        // SAFETY: isHomRef()Z was resolved on this borrowed receiver.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.hom_ref,
                ReturnType::Primitive(Primitive::Boolean),
                &[],
            )?
            .z()
        }
    }
    pub(crate) fn ploidy(&self, env: &mut JNIEnv) -> Result<i32> {
        use jni::signature::{Primitive, ReturnType};
        // SAFETY: getPloidy()I was resolved on this borrowed receiver.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.ploidy,
                ReturnType::Primitive(Primitive::Int),
                &[],
            )?
            .i()
        }
    }
    fn depth(&self, env: &mut JNIEnv) -> Result<i32> {
        use jni::signature::{Primitive, ReturnType};
        // SAFETY: getDP()I was resolved on this borrowed receiver.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.dp,
                ReturnType::Primitive(Primitive::Int),
                &[],
            )?
            .i()
        }
    }
    pub(crate) fn quality(&self, env: &mut JNIEnv) -> Result<i32> {
        use jni::signature::{Primitive, ReturnType};
        // SAFETY: getGQ()I was resolved on this borrowed receiver.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.gq,
                ReturnType::Primitive(Primitive::Int),
                &[],
            )?
            .i()
        }
    }
    pub(crate) fn non_informative(&self, env: &mut JNIEnv) -> Result<bool> {
        use jni::signature::{Primitive, ReturnType};
        // SAFETY: isNonInformative()Z is bound to this genotype's live class.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.non_informative,
                ReturnType::Primitive(Primitive::Boolean),
                &[],
            )?
            .z()
        }
    }
    pub(crate) fn pl<'a>(
        &self,
        env: &mut JNIEnv<'a>,
    ) -> Result<jni::objects::JIntArray<'a>> {
        // SAFETY: getPL()[I was resolved on this live genotype's class.
        unsafe {
            env.call_method_unchecked(self.genotype, self.methods.pl, jni::signature::ReturnType::Array, &[])?
                .l().map(Into::into)
        }
    }
    pub(crate) fn arrays<'a>(
        &self,
        env: &mut JNIEnv<'a>,
    ) -> Result<(jni::objects::JIntArray<'a>, jni::objects::JIntArray<'a>)> {
        use jni::signature::ReturnType;
        let pl = self.pl(env)?;
        // SAFETY: getAD()[I was resolved on this live genotype's class.
        unsafe {
            let ad = env
                .call_method_unchecked(self.genotype, self.methods.ad, ReturnType::Array, &[])?
                .l()?;
            Ok((pl, ad.into()))
        }
    }
    pub(crate) fn alleles<'a>(&self, env: &mut JNIEnv<'a>) -> Result<JObject<'a>> {
        // SAFETY: bound getAlleles()Ljava/util/List; has no parameters.
        unsafe {
            env.call_method_unchecked(
                self.genotype,
                self.methods.alleles,
                jni::signature::ReturnType::Object,
                &[],
            )?
            .l()
        }
    }
}

pub fn excludeFromAnnotations(env: &mut JNIEnv, oldGT: &JObject) -> Result<bool> {
    let view = GenotypeView::new(env, oldGT)?;
    exclude_bound(env, &view)
}

pub(crate) fn exclude_bound(env: &mut JNIEnv, view: &GenotypeView) -> Result<bool> {
    use jni::signature::{Primitive, ReturnType};
    let ids = &view.methods;
    let oldGT = view.genotype;
    // SAFETY: resolve used this live receiver's class, with the indicated
    // primitive signatures. The short-circuit order is observable to subtypes.
    let boolean = ReturnType::Primitive(Primitive::Boolean);
    let int = ReturnType::Primitive(Primitive::Int);
    unsafe {
        let hom_ref_or_no_call = env
            .call_method_unchecked(oldGT, ids.hom_ref, boolean.clone(), &[])?
            .z()?
            || env
                .call_method_unchecked(oldGT, ids.no_call, boolean.clone(), &[])?
                .z()?;
        if !hom_ref_or_no_call {
            return Ok(false);
        }
        if ids.fast_genotype {
            // HTSJDK's final FastGenotype has immutable DP and GQ. Its inherited
            // hasDP and hasGQ each repeat the corresponding getter and compare
            // against -1. Accept absent or zero depth, but require
            // an explicitly present zero quality.
            let depth = env
                .call_method_unchecked(oldGT, ids.dp, int.clone(), &[])?
                .i()?;
            return Ok(matches!(depth, -1 | 0)
                && env.call_method_unchecked(oldGT, ids.gq, int, &[])?.i()? == 0);
        }
        // Other implementations may override any of the four accessors.
        Ok((!env
            .call_method_unchecked(oldGT, ids.has_dp, boolean.clone(), &[])?
            .z()?
            || env
                .call_method_unchecked(oldGT, ids.dp, int.clone(), &[])?
                .i()?
                == 0)
            && env
                .call_method_unchecked(oldGT, ids.has_gq, boolean, &[])?
                .z()?
            && env.call_method_unchecked(oldGT, ids.gq, int, &[])?.i()? == 0)
    }
}

pub fn assignNoCallsAnnotationExcludedGenotypes<'a>(
    env: &mut JNIEnv<'a>,
    genotypes: &JObject,
) -> Result<JObject<'a>> {
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    transform(env, genotypes, list, |env, old| {
        if !excludeFromAnnotations(env, old)? {
            return Ok(None);
        }
        let builder = builder(env, old)?;
        set_alleles(env, &builder, old, None)?;
        make(env, &builder).map(Some)
    })
}

pub fn addGenotypingAnnotations<'j>(
    env: &mut JNIEnv<'j>,
    originalAttributes: &JObject,
    newVC: &JObject,
) -> Result<JObject<'j>> {
    use crate::gatk_vcf_constants::{
        AS_QUAL_KEY, MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY,
        NUMBER_OF_DISCOVERED_ALLELES_KEY,
    };
    let attrs = env.new_object(
        "java/util/LinkedHashMap",
        "(Ljava/util/Map;)V",
        &[originalAttributes.into()],
    )?;
    // MLEAC and MLEAF are copied even if absent. Optional annotations only
    // override the original value when emitted by the genotyper.
    for (name, optional) in [
        (MLE_ALLELE_COUNT_KEY, false),
        (MLE_ALLELE_FREQUENCY_KEY, false),
        (NUMBER_OF_DISCOVERED_ALLELES_KEY, true),
        (AS_QUAL_KEY, true),
    ] {
        let key = string_key(env, name)?;
        if optional
            && !invoke!(
                env,
                newVC,
                "hasAttribute",
                "(Ljava/lang/String;)Z",
                &[(&key).into()]
            )?
            .z()?
        {
            continue;
        }
        let val = invoke!(
            env,
            newVC,
            "getAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[(&key).into()],
        )?
        .l()?;
        invoke!(
            env,
            &attrs,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&key).into(), (&val).into()],
        )?;
    }
    let copy = env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[newVC.into()],
    )?;
    let updated = invoke!(
        env,
        copy,
        "attributes",
        "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&attrs).into()],
    )?
    .l()?;
    invoke!(
        env,
        updated,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[],
    )?
    .l()
}

pub fn subsetAlleleSpecificFormatFields<'j>(
    env: &mut JNIEnv<'j>,
    outputHeader: &JObject,
    originalGs: &JObject,
    relevantIndices: &[i32],
) -> Result<JObject<'j>> {
    let size = invoke!(env, originalGs, "size", "()I", &[])?.i()?;
    let newGTs = env
        .call_static_method(
            "htsjdk/variant/variantcontext/GenotypesContext",
            "create",
            "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[size.into()],
        )?
        .l()?;
    let integer = env
        .get_static_field(
            "htsjdk/variant/vcf/VCFHeaderLineCount",
            "INTEGER",
            "Lhtsjdk/variant/vcf/VCFHeaderLineCount;",
        )?
        .l()?;
    transform(env, originalGs, newGTs, |env, g| {
        let gb = builder(env, g)?;
        let attrs = invoke!(env, g, "getExtendedAttributes", "()Ljava/util/Map;", &[])?.l()?;
        let keys = invoke!(env, attrs, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(48,|env| -> Result<()> {
                let key=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
                let line=invoke!(env,outputHeader,"getFormatHeaderLine","(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",&[(&key).into()])?.l()?;
                if line.is_null(){
                    env.throw_new("java/lang/NullPointerException",r#"Cannot invoke "htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()" because "headerLine" is null"#)?;
                    return Err(Error::JavaException);
                }
                let count=invoke!(env,&line,"getCountType","()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",&[])?.l()?;
                let scalar=env.is_same_object(&count,&integer)? && invoke!(env,&line,"getCount","()I",&[])?.i()?==1;
                let count=if scalar {count} else {invoke!(env,&line,"getCountType","()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",&[])?.l()?};
                let raw=invoke!(env,g,"getAnyAttribute","(Ljava/lang/String;)Ljava/lang/Object;",&[(&key).into()])?.l()?;
                let attr=if scalar {raw} else {
                    let list=crate::variant_context_getters::attributeToList(env,&raw)?;
                    crate::reference_confidence_variant_context_merger::generateAnnotationValueVector(env,&count,&list,relevantIndices)?
                };
                invoke!(env,&gb,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&attr).into()])?;
                Ok(())
            })?;
        }
        make(env, &gb).map(Some)
    })
}

/// Values that the Java engine retains between initialize and setupVCFWriter.
/// A sample collection is obtained from the input header at initialization.
pub struct WriterParameters<'a, 'j> {
    pub inputVCFHeader: &'a JObject<'j>,
    pub sampleNameSet: &'a JObject<'j>,
    pub defaultToolVCFHeaderLines: &'a JObject<'j>,
    pub keepCombined: bool,
    pub dbsnp: bool,
    pub annotateNumberOfAllelesDiscovered: bool,
}

const GVCF_BLOCK: &str = "GVCFBlock";
pub fn setupVCFWriter<'j>(
    env: &mut JNIEnv<'j>,
    params: &WriterParameters,
    registry: &mut crate::gatk_vcf_header_lines::GATKVCFHeaderLines,
    vcfWriter: &impl crate::genotype_gvcfs::GenotypeWriter,
    getVCFAnnotationDescriptions: impl FnOnce(
        &mut JNIEnv<'j>,
        bool,
    ) -> crate::reference_types::HtsResult<JObject<'j>>,
    outputHeader: &mut JObject<'j>,
) -> crate::reference_types::HtsResult<()> {
    use crate::gatk_vcf_constants::{
        AS_QUAL_KEY, AS_RAW_QUAL_APPROX_KEY, LOW_QUAL_FILTER_NAME, MLE_ALLELE_COUNT_KEY,
        MLE_ALLELE_FREQUENCY_KEY,
    };
    use crate::reference_types::HtsResult;
    let input = env
        .call_method(
            params.inputVCFHeader,
            "getMetaDataInInputOrder",
            "()Ljava/util/Set;",
            &[],
        )?
        .l()?;
    let headerLines = env.new_object(
        "java/util/LinkedHashSet",
        "(Ljava/util/Collection;)V",
        &[(&input).into()],
    )?;
    let addAll = |env: &mut JNIEnv, lines: &JObject| -> Result<()> {
        env.call_method(
            &headerLines,
            "addAll",
            "(Ljava/util/Collection;)Z",
            &[lines.into()],
        )?;
        Ok(())
    };
    addAll(env, params.defaultToolVCFHeaderLines)?;

    let iter = env
        .call_method(&headerLines, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let prefix = env.new_string(GVCF_BLOCK)?;
    while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let line = env
                .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let key = env
                .call_method(&line, "getKey", "()Ljava/lang/String;", &[])?
                .l()?;
            if env
                .call_method(
                    &key,
                    "startsWith",
                    "(Ljava/lang/String;)Z",
                    &[(&prefix).into()],
                )?
                .z()?
            {
                env.call_method(&iter, "remove", "()V", &[])?;
            }
            Ok(())
        })?;
    }
    let descriptions = getVCFAnnotationDescriptions(env, false)?;
    addAll(env, &descriptions)?;
    let info = crate::genotyping_engine::getAppropriateVCFInfoHeaders(
        env,
        registry,
        params.annotateNumberOfAllelesDiscovered,
    )?;
    addAll(env, &info)?;
    let add = |env: &mut JNIEnv, line: JObject| -> Result<()> {
        env.call_method(
            &headerLines,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&line).into()],
        )?;
        Ok(())
    };
    for id in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
        let line = registry.getInfoLine(env, id, false)?;
        add(env, line)?;
    }
    let rgq = registry.getFormatLine(env, REFERENCE_GENOTYPE_QUALITY, false)?;
    add(env, rgq)?;
    const STANDARD: &str = "htsjdk/variant/vcf/VCFStandardHeaderLines";
    let dp = env.new_string("DP")?;
    let depth = env
        .call_static_method(
            STANDARD,
            "getInfoLine",
            "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
            &[(&dp).into()],
        )?
        .l()?;
    add(env, depth)?;
    if params.keepCombined {
        for id in [AS_QUAL_KEY, AS_RAW_QUAL_APPROX_KEY] {
            let line = registry.getInfoLine(env, id, false)?;
            add(env, line)?;
        }
    }
    if params.dbsnp {
        let db = env.new_string("DB")?;
        let keys = env.new_object_array(1, "java/lang/String", &db)?;
        env.call_static_method(
            STANDARD,
            "addStandardInfoLines",
            "(Ljava/util/Set;Z[Ljava/lang/String;)Ljava/util/Set;",
            &[(&headerLines).into(), true.into(), (&keys).into()],
        )?;
    }
    let filter = crate::gatk_vcf_header_lines::getFilterLine(env, LOW_QUAL_FILTER_NAME)?;
    add(env, filter)?;

    let samples = env.new_object(
        "java/util/TreeSet",
        "(Ljava/util/Collection;)V",
        &[params.sampleNameSet.into()],
    )?;
    *outputHeader = env.new_object(
        "htsjdk/variant/vcf/VCFHeader",
        "(Ljava/util/Set;Ljava/util/Set;)V",
        &[(&headerLines).into(), (&samples).into()],
    )?;
    vcfWriter.writeHeader(env, outputHeader)
}

/// The presence of somatic thresholds selects regenotypeSomaticVC. Keep
/// includeNonVariants (the traversal mode) separate from outputNonVariants
/// (the per-locus request, which also includes forced output intervals).
#[derive(Clone, Copy)]
pub struct SomaticThresholds {
    pub tlodThreshold: f64,
    pub sqThreshold: f64,
    pub afTolerance: f64,
}
pub struct RegionSettings {
    pub includeNonVariants: bool,
    pub somaticInput: Option<SomaticThresholds>,
    pub dragStrMaximumLength: Option<i32>,
    pub dontUseDragstrPriors: bool,
}

use crate::{
    reference_context::ReferenceContext, reference_types::HtsResult,
    simple_interval::SimpleInterval,
};

/// Traversal state for GenotypeGVCFsEngine. Both headers and the
/// requested reducible keys belong to this traversal. The merger retains
/// its per-instance warnings across loci, including in forced intervals.
pub struct GenotypeGVCFsEngine<'a, 'j> {
    pub includeNonVariants: bool,
    pub dragStrMaximumLength: Option<i32>,
    pub dontUseDragstrPriors: bool,
    pub inputVCFHeader: &'a JObject<'j>,
    pub outputHeader: &'a JObject<'j>,
    pub keepSB: bool,
    pub requestedReducibleKeys: &'a JObject<'j>,
    pub merger: &'a crate::reference_confidence_variant_context_merger::ReferenceConfidenceVariantContextMerger,
}

impl<'j> GenotypeGVCFsEngine<'_, 'j> {
    pub fn callRegion(
        &self,
        env: &mut JNIEnv<'j>,
        loc: &SimpleInterval,
        variants: &JObject,
        reference: &mut ReferenceContext<'_, 'j>,
        calls: &mut impl GermlineCalls<'j>,
        outputNonVariants: bool,
    ) -> HtsResult<JObject<'j>> {
        self.callRegionForTraversal(
            env, loc, variants, reference, calls, outputNonVariants,
            crate::reference_confidence_variant_context_merger::MergeInput::External,
        )
    }

    // Only the GenomicsDB traversal owns both the decoder and the input
    // record. Public callRegion may receive arbitrary Java implementations.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn callRegionForTraversal(
        &self,
        env: &mut JNIEnv<'j>,
        loc: &SimpleInterval,
        variants: &JObject,
        reference: &mut ReferenceContext<'_, 'j>,
        calls: &mut impl GermlineCalls<'j>,
        outputNonVariants: bool,
        input: crate::reference_confidence_variant_context_merger::MergeInput,
    ) -> HtsResult<JObject<'j>> {
        use crate::{
            allele_subsetting_utils::MappingError,
            reference_confidence_variant_context_merger::{MergeInput, MergeOptions},
            reference_types::Failure,
        };
        // A private singleton from the DB either starts here (one match)
        // or spans the locus (no matches, hence the original list). Both
        // outcomes feed exactly that record to the read-only merger.
        let singleton = self.includeNonVariants && input == MergeInput::DatabaseAllSites
            && invoke!(env, variants, "size", "()I", &[])?.i()? == 1;
        let subset = getVariantSubsetToProcess(
            env, loc, variants, self.includeNonVariants && !singleton,
        )?;
        let variantsToProcess = subset.as_ref().unwrap_or(variants);
        let radius = referenceWindow(self.dragStrMaximumLength, self.dontUseDragstrPriors);
        reference.setWindow(env, radius, radius)?;
        calls.setReferenceContext(env, reference)?;
        let base = reference.getBase(env)?;
        let options = MergeOptions {
            header: self.inputVCFHeader,
            requestedReducibleKeys: self.requestedReducibleKeys,
            removeNonRefSymbolicAllele: true,
            samplesAreUniquified: false,
            useRemappedAllelesForGenotyping: false,
        };
        let mergedVC = self
            .merger
            .mergeInterval(
                env, variantsToProcess, loc, base, options,
                input,
            )
            .map_err(|err| match err {
                MappingError::BadInput(failure) => failure,
                MappingError::Jni(e) => Failure::from(e),
                MappingError::UserException(message) => Failure(2, message),
                MappingError::Java(message) => {
                    if let Some(bad) = message.strip_prefix(
                        "org.broadinstitute.hellbender.exceptions.UserException$BadInput: ",
                    ) {
                        Failure(2, bad.to_owned()).with_java_trace(
                            "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                            &[],
                        )
                    } else {
                        Failure(3, message)
                    }
                }
            })?;
        let Some(mergedVC) = mergedVC else {
            return Ok(JObject::null());
        };
        if let Some((thresholds,maxAltAlleles)) = self.merger.somaticInput {
            return regenotypeSomaticVC(
                env, mergedVC, outputNonVariants, self.outputHeader, thresholds, maxAltAlleles,
            ).map_err(|e| engineSite("callRegion",137).propagates(env,e));
        }
        regenotypeVC(
            env,
            mergedVC,
            reference,
            outputNonVariants,
            self.outputHeader,
            self.keepSB,
            calls,
        ).at_pending(env, engineSite("callRegion", 138))
    }
}

fn referenceWindow(maximum: Option<i32>, skip: bool) -> i32 {
    match maximum {
        Some(radius) if !skip => radius,
        _ => 10,
    }
}

/// Operations on the current genotyping engine and variant merger.
/// Implementations also carry the feature context, merger and genotyping engine.
pub trait RegionCalls<'j> {
    fn setReferenceContext(
        &mut self,
        env: &mut JNIEnv<'j>,
        reference: &ReferenceContext<'_, 'j>,
    ) -> HtsResult<()>;
    fn merge(
        &mut self,
        env: &mut JNIEnv<'j>,
        variants: &JObject,
        loc: &SimpleInterval,
        base: i8,
        removeNonRefSymbolicAllele: bool,
        samplesAreUniquified: bool,
    ) -> HtsResult<JObject<'j>>;
    fn regenotypeVC(
        &mut self,
        env: &mut JNIEnv<'j>,
        originalVC: JObject<'j>,
        reference: &mut ReferenceContext<'_, 'j>,
        includeNonVariants: bool,
    ) -> HtsResult<JObject<'j>>;
    fn regenotypeSomaticVC(
        &mut self,
        env: &mut JNIEnv<'j>,
        originalVC: JObject<'j>,
        reference: &mut ReferenceContext<'_, 'j>,
        includeNonVariants: bool,
        thresholds: SomaticThresholds,
    ) -> HtsResult<JObject<'j>>;
}
pub fn callRegion<'j>(
    env: &mut JNIEnv<'j>,
    settings: &RegionSettings,
    loc: &SimpleInterval,
    variants: &JObject,
    reference: &mut ReferenceContext<'_, 'j>,
    ops: &mut impl RegionCalls<'j>,
    outputNonVariants: bool,
) -> HtsResult<JObject<'j>> {
    let subset = getVariantSubsetToProcess(env, loc, variants, settings.includeNonVariants)?;
    let variantsToProcess = subset.as_ref().unwrap_or(variants);
    let radius = referenceWindow(settings.dragStrMaximumLength, settings.dontUseDragstrPriors);
    reference.setWindow(env, radius, radius)?;
    ops.setReferenceContext(env, reference)?;
    let base = reference.getBase(env)?;
    let mergedVC = ops.merge(env, variantsToProcess, loc, base, true, false)?;
    if let Some(thresholds) = settings.somaticInput {
        ops.regenotypeSomaticVC(env, mergedVC, reference, outputNonVariants, thresholds)
    } else {
        ops.regenotypeVC(env, mergedVC, reference, outputNonVariants)
    }
}

/// None means reuse the original list, preserving its identity and order.
fn getVariantSubsetToProcess<'j>(
    env: &mut JNIEnv<'j>,
    loc: &SimpleInterval,
    preProcessedVariants: &JObject,
    includeNonVariants: bool,
) -> HtsResult<Option<JObject<'j>>> {
    if !includeNonVariants {
        return Ok(None);
    }
    let iter = invoke!(env, preProcessedVariants, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    // A spanning block usually has no matching start. Keep the same iterator
    // and getter order, but create a list only once a record matches.
    let mut matchingStart = JObject::null();
    let mut matches = 0;
    while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
        let vc = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let vc = env.auto_local(vc);
        if invoke!(env, &vc, "getStart", "()I", &[])?.i()? == loc.getStart() {
            if matchingStart.is_null() {
                matchingStart = env.new_object("java/util/ArrayList", "()V", &[])?;
            }
            invoke!(env,
                &matchingStart,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*vc).into()],
            )?;
            matches += 1;
        }
    }
    match matches {
        0 => Ok(None),
        1 => Ok(Some(matchingStart)),
        _ => {
            let first = env
                .call_method(&matchingStart, "get", "(I)Ljava/lang/Object;", &[0.into()])?
                .l()?;
            let contig = crate::reference_types::text(env, &first, "getContig")?;
            let start = env.call_method(&first, "getStart", "()I", &[])?.i()?;
            let end = env.call_method(&first, "getEnd", "()I", &[])?.i()?;
            let at = SimpleInterval::new(Some(&contig), start, end).map_err(String::from)?;
            Err(crate::numt_diagnostics::native_error(
                env,
                "java.lang.IllegalStateException",
                "java/lang/IllegalStateException",
                &format!("Variant input contains more than one variant starting at location: {at}"),
                &[crate::java_stack_trace::Site::new(
                    "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsEngine",
                    "getVariantSubsetToProcess",
                    "GenotypeGVCFsEngine.java",
                    369,
                )],
            )?)
        }
    }
}

/// The hom-ref predicate is passed to annotateContext exactly as in the
/// five-argument overload. It is a positive selection despite its Java name.
#[derive(Copy, Clone)]
pub enum AnnotationSelection {
    All,
    HomRef,
}
impl AnnotationSelection {
    pub fn addAnnot(self, registered_name: &str) -> bool {
        matches!(self, Self::All) || annotationShouldBeSkippedForHomRefSites(registered_name)
    }
}
fn annotationShouldBeSkippedForHomRefSites(registered_name: &str) -> bool {
    // Concrete RankSumTest (including AS_RankSumTest) and mapping quality
    // implementations in the pinned plugin registry.
    matches!(
        registered_name,
        "BaseQualityRankSumTest"
            | "ClippingRankSumTest"
            | "LikelihoodRankSumTest"
            | "MappingQualityRankSumTest"
            | "ReadPosRankSumTest"
            | "AS_BaseQualityRankSumTest"
            | "AS_MappingQualityRankSumTest"
            | "AS_ReadPosRankSumTest"
            | "RMSMappingQuality"
            | "AS_RMSMappingQuality"
    )
}

/// The genotyping engines, annotations, features and reference belong to
/// the current traversal. Use the force-output engine only when requested.
pub trait GermlineCalls<'j> {
    // The three-argument calculateGenotypes overload takes no genotype
    // prior. Stateful callers may also retain the current reference window.
    fn setReferenceContext(
        &mut self,
        _env: &mut JNIEnv<'j>,
        _reference: &ReferenceContext<'_, 'j>,
    ) -> HtsResult<()> {
        Ok(())
    }

    fn calculateGenotypes(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        forceOutput: bool,
    ) -> HtsResult<JObject<'j>>;
    fn finalizeAnnotations(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        originalVC: &JObject,
    ) -> HtsResult<JObject<'j>>;
    fn annotateContext(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        reference: &mut ReferenceContext<'_, 'j>,
        selection: AnnotationSelection,
    ) -> HtsResult<JObject<'j>>;
}

fn hasDepth(env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
    let key = string_key(env, "DP")?;
    Ok(invoke!(
        env,
        vc,
        "getAttributeAsInt",
        "(Ljava/lang/String;I)I",
        &[(&key).into(), 0.into()]
    )?
    .i()?
        > 0)
}
fn getGenotypes<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> Result<JObject<'j>> {
    invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()
}
fn variantBuilder<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> Result<JObject<'j>> {
    env.new_object(
        "htsjdk/variant/variantcontext/VariantContextBuilder",
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )
}
fn setGenotypes<'j>(env: &mut JNIEnv<'j>, b: &JObject, gs: &JObject) -> Result<JObject<'j>> {
    invoke!(
        env,
        b,
        "genotypes",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[gs.into()]
    )?
    .l()
}
fn buildVariant<'j>(env: &mut JNIEnv<'j>, b: &JObject) -> Result<JObject<'j>> {
    invoke!(
        env,
        b,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()
}
fn relevantIndices(
    env: &mut JNIEnv,
    regenotypedVC: &JObject,
    originalVC: &JObject,
) -> Result<Vec<i32>> {
    let alleles = invoke!(env, regenotypedVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let iter = invoke!(env, &alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let mut indices = Vec::new();
    while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
        let allele = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let allele = env.auto_local(allele);
        let input = invoke!(env, originalVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let input = env.auto_local(input);
        indices.push(
            invoke!(
                env,
                &input,
                "indexOf",
                "(Ljava/lang/Object;)I",
                &[(&*allele).into()]
            )?
            .i()?,
        );
    }
    Ok(indices)
}

/// Re-genotype a merged germline record. The result is a nullable HTSJDK
/// VariantContext. Call within the JNI local frame for this locus.
pub fn regenotypeVC<'j>(
    env: &mut JNIEnv<'j>,
    originalVC: JObject<'j>,
    reference: &mut ReferenceContext<'_, 'j>,
    includeNonVariants: bool,
    outputHeader: &JObject,
    keepSB: bool,
    ops: &mut impl GermlineCalls<'j>,
) -> HtsResult<JObject<'j>> {
    use crate::gatk_variant_context_utils::{isProperlyPolymorphic, reverseTrimAlleles};
    crate::annotation_values::require_variant(env, &originalVC)?;
    let variant = invoke!(env, &originalVC, "isVariant", "()Z", &[])?.z()?;
    let result = if variant && hasDepth(env, &originalVC)?
    {
        let regenotypedVC = ops.calculateGenotypes(env, &originalVC, includeNonVariants)?;
        if regenotypedVC.is_null() {
            return Ok(regenotypedVC);
        }
        let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
        let deletions = crate::gatk_vcf_constants::SpanningDeletionAlleles::new(env, &class)?;
        if !(isProperlyPolymorphic(env, &regenotypedVC, &deletions)? || includeNonVariants) {
            return Ok(JObject::null());
        }
        // Reducible annotations are keyed on the original untrimmed alleles.
        let attrs = invoke!(env, &originalVC, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
        let withGenotypingAnnotations = addGenotypingAnnotations(env, &attrs, &regenotypedVC)?;
        let withAnnotations =
            ops.finalizeAnnotations(env, &withGenotypingAnnotations, &originalVC)?;
        let indices = relevantIndices(env, &regenotypedVC, &originalVC)?;
        let trimmed = reverseTrimAlleles(env, &withAnnotations)?;
        let gs = getGenotypes(env, &trimmed)?;
        let updatedGTs = subsetAlleleSpecificFormatFields(env, outputHeader, &gs, &indices)?;
        let builder = variantBuilder(env, &trimmed)?;
        let updated=invoke!(env,&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&updatedGTs).into()])?.l()?;
        buildVariant(env, &updated)?
    } else {
        originalVC
    };
    // A polymorphic record must retain SB through annotation. Hom-ref
    // calls are created before annotation and do not retain SB.
    if invoke!(env, &result, "isPolymorphicInSamples", "()Z", &[])?.z()? && hasDepth(env, &result)?
    {
        let vcBuilder = variantBuilder(env, &result)?;
        let gs = getGenotypes(env, &result)?;
        let assigned = assignNoCallsAnnotationExcludedGenotypes(env, &gs)?;
        setGenotypes(env, &vcBuilder, &assigned)?;
        let masked = buildVariant(env, &vcBuilder)?;
        let annotated = ops.annotateContext(env, &masked, reference, AnnotationSelection::All)
            .at_pending(env, engineSite("regenotypeVC", 189))?;
        let b = variantBuilder(env, &annotated)?;
        let clean = cleanupGenotypeAnnotations(env, &annotated, false, keepSB)?;
        let b = setGenotypes(env, &b, &clean)?;
        Ok(buildVariant(env, &b)?)
    } else if includeNonVariants {
        let b = variantBuilder(env, &result)?;
        let concrete_reference = !variant && {
            let class = env.get_object_class(&result)?;
            let expected = env.find_class("htsjdk/variant/variantcontext/VariantContext")?;
            env.is_same_object(class, expected)?
        };
        let clean = cleanup_genotypes(env, &result, true, false, concrete_reference)?;
        let b = setGenotypes(env, &b, &clean)?;
        let preannotated = buildVariant(env, &b)?;
        ops.annotateContext(env, &preannotated, reference, AnnotationSelection::HomRef)
            .at_pending(env, engineSite("regenotypeVC", 194))
    } else {
        Ok(JObject::null())
    }
}

use crate::{
    allele_frequency_calculator::AlleleFrequencyCalculator,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection,
    genotyping_engine::{
        CallAttributes, GenotypingArguments, GenotypingEngine, GenotypingOperations,
    },
    minimal_genotyping_engine::MinimalGenotypingEngine,
    output_mode::OutputMode,
    standard_caller_argument_collection::StandardCallerArgumentCollection,
};

/// Each engine has its own upstream deletion queue and one-shot warnings.
/// A forced call must never advance the state used by the normal engine.
pub struct GenotypeCallers {
    genotypingEngine: Caller,
    forceOutputGenotypingEngine: Caller,
}
pub(crate) struct Caller {
    engine: GenotypingEngine<MinimalGenotypingEngine>,
    arguments: GenotypingArguments,
    operations: Operations,
}
struct Operations {
    usePLsToAssign: bool,
    privateMerged: bool,
    alleleFrequencyCalculator: AlleleFrequencyCalculator,
    hasWarned: bool,
}
impl<'j> GenotypingOperations<'j> for Operations {
    fn usePLsToAssign(&self) -> bool {
        self.usePLsToAssign
    }
    fn warn(&mut self, env: &mut JNIEnv<'j>, message: &str, once: bool) -> HtsResult<()> {
        if !once || !self.hasWarned {
            crate::logging_utils::log(
                env,
                "org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine",
                "warn",
                message,
            )?;
            self.hasWarned |= once;
        }
        Ok(())
    }
    fn calculate(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        ploidy: i32,
    ) -> HtsResult<crate::af_calculation_result::AFCalculationResult<'j>> {
        self.alleleFrequencyCalculator.calculateImpl(env, vc, ploidy, self.privateMerged)
    }
}
impl Caller {
    pub(crate) fn calculateGenotypes<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        spanning: &crate::gatk_vcf_constants::SpanningDeletionAlleles,
    ) -> HtsResult<JObject<'j>> {
        self.engine.calculateGenotypes(env, vc, &self.arguments, spanning, &mut self.operations)
    }
    pub(crate) fn new(
        env: &mut JNIEnv,
        configuration: StandardCallerArgumentCollection<'_>,
        doAlleleSpecificCalcs: bool,
    ) -> HtsResult<Self> {
        let args = configuration.genotypeArgs;
        let policy = MinimalGenotypingEngine {
            annotateAllSitesWithPLs: configuration.annotateAllSitesWithPLs,
        };
        let engine = GenotypingEngine::new(
            policy,
            configuration.outputMode,
            args.standardConfidenceForCalling,
        );
        let Some(snp) = args.snpHeterozygosity else {
            env.throw_new("java/lang/NullPointerException","Cannot invoke \"java.lang.Double.doubleValue()\" because \"genotypeArgs.snpHeterozygosity\" is null")?;
            return Err(Error::JavaException.into());
        };
        let calculator = AlleleFrequencyCalculator::makeCalculator(
            env,
            snp,
            args.heterozygosityStandardDeviation,
            args.indelHeterozygosity,
            args.samplePloidy,
        )?;
        Ok(Self {
            engine,
            arguments: GenotypingArguments {
                samplePloidy: args.samplePloidy,
                maxAlternateAlleles: args.maxAlternateAlleles,
                usePosteriorProbabilitiesToCalculateQual: args
                    .usePosteriorProbabilitiesToCalculateQual,
                attributes: CallAttributes {
                    doAlleleSpecificCalcs,
                    annotateNumberOfAllelesDiscovered: args.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED,
                },
            },
            operations: Operations {
                privateMerged: false,
                usePLsToAssign: args.genotypeAssignmentMethod == GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
                alleleFrequencyCalculator: calculator,
                hasWarned: false,
            },
        })
    }
}
impl GenotypeCallers {
    fn fromAnnotations(
        env: &mut JNIEnv,
        genotypeArgs: &GenotypeCalculationArgumentCollection,
        annotations: &crate::variant_annotator_engine::VariantAnnotatorEngine,
    ) -> HtsResult<Self> {
        let alleleSpecific = annotations
            .getInfoAnnotations()
            .any(crate::annotation_utils::isAlleleSpecific);
        Self::initialize(env, genotypeArgs, alleleSpecific)
    }

    pub fn initialize(
        env: &mut JNIEnv,
        genotypeArgs: &GenotypeCalculationArgumentCollection<'_>,
        doAlleleSpecificCalcs: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            genotypingEngine: Caller::new(
                env,
                Self::createMinimalArgs(genotypeArgs, false),
                doAlleleSpecificCalcs,
            )?,
            forceOutputGenotypingEngine: Caller::new(
                env,
                Self::createMinimalArgs(genotypeArgs, true),
                doAlleleSpecificCalcs,
            )?,
        })
    }
    pub fn createMinimalArgs<'a>(
        genotypeArgs: &GenotypeCalculationArgumentCollection<'a>,
        forceOutput: bool,
    ) -> StandardCallerArgumentCollection<'a> {
        let mut args = genotypeArgs.clone();
        args.genotypeAssignmentMethod = GenotypeAssignmentMethod::PREFER_PLS;
        let output = if forceOutput {
            OutputMode::EMIT_ALL_ACTIVE_SITES
        } else {
            OutputMode::EMIT_VARIANTS_ONLY
        };
        StandardCallerArgumentCollection::withGenotypeArgs(args, output)
    }
    pub fn calculateGenotypes<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        forceOutput: bool,
        spanning: &crate::gatk_vcf_constants::SpanningDeletionAlleles,
    ) -> HtsResult<JObject<'j>> {
        let selected = if forceOutput {
            &mut self.forceOutputGenotypingEngine
        } else {
            &mut self.genotypingEngine
        };
        selected.calculateGenotypes(env, vc, spanning)
    }
}

/// Germline traversal state. The caller retains the HTSJDK allele constants
/// in the traversal's outer JNI frame and reuses them at every site.
pub struct GermlineGenotyping<'a, 'j> {
    pub genotyping: GenotypeCallers,
    pub annotations: &'a crate::variant_annotator_engine::VariantAnnotatorEngine,
    pub spanning: &'a crate::gatk_vcf_constants::SpanningDeletionAlleles<'j>,
}

impl<'a, 'j> GermlineGenotyping<'a, 'j> {
    pub fn initialize(
        env: &mut JNIEnv,
        genotypeArgs: &GenotypeCalculationArgumentCollection,
        annotations: &'a crate::variant_annotator_engine::VariantAnnotatorEngine,
        spanning: &'a crate::gatk_vcf_constants::SpanningDeletionAlleles<'j>,
    ) -> HtsResult<Self> {
        Ok(Self {
            genotyping: GenotypeCallers::fromAnnotations(env, genotypeArgs, annotations)?,
            annotations,
            spanning,
        })
    }
}

pub struct GermlineLocus<'a, 'j> {
    callers: &'a mut GenotypeCallers,
    annotations: &'a crate::variant_annotator_engine::VariantAnnotatorEngine,
    spanning: &'a crate::gatk_vcf_constants::SpanningDeletionAlleles<'j>,
    features: &'a mut crate::feature_manager::FeatureManager,
    loc: &'a SimpleInterval,
}
impl<'j> crate::genotype_gvcfs::GermlineTraversal for GermlineGenotyping<'_, 'j> {
    type Calls<'a>
        = GermlineLocus<'a, 'j>
    where
        Self: 'a;
    fn atLocus<'a>(
        &'a mut self,
        features: &'a mut crate::feature_manager::FeatureManager,
        loc: &'a SimpleInterval,
    ) -> Self::Calls<'a> {
        GermlineLocus {
            callers: &mut self.genotyping,
            annotations: self.annotations,
            spanning: self.spanning,
            features,
            loc,
        }
    }
}

fn unavailable(name: &str) -> crate::reference_types::Failure {
    crate::reference_types::Failure(
        3,
        format!("Missing germline annotation implementation: {name}"),
    )
}

// The native engine dispatches the built-in annotations before reaching the
// extension interface. An unresolved extension must never drop a field.
impl<'j> crate::variant_annotator_engine::AnnotationCalls<'j> for AnnotationSelection {
    fn addAnnot(&mut self, _: &mut JNIEnv<'j>, name: &'static str) -> HtsResult<bool> {
        Ok(AnnotationSelection::addAnnot(*self, name))
    }
    fn annotateGenotype(
        &mut self,
        _: &mut JNIEnv<'j>,
        name: &'static str,
        _: &JObject,
        _: &JObject,
        _: &JObject,
        _: bool,
    ) -> HtsResult<()> {
        Err(unavailable(name))
    }
    fn annotateInfo(
        &mut self,
        _: &mut JNIEnv<'j>,
        name: &'static str,
        _: &JObject,
        _: crate::variant_annotator_engine::InfoMode,
    ) -> HtsResult<JObject<'j>> {
        Err(unavailable(name))
    }
}
/// Reference-backed INFO fields access the traversal window on demand.
pub struct GermlineAnnotations<'a, 'b, 'j> {
    pub selection: AnnotationSelection,
    pub flow: &'a crate::flow_annotator_base::FlowAnnotations,
    pub reference: &'a mut ReferenceContext<'b, 'j>,
}
impl<'j> crate::variant_annotator_engine::AnnotationCalls<'j> for GermlineAnnotations<'_, '_, 'j> {
    fn addAnnot(&mut self, _: &mut JNIEnv<'j>, name: &'static str) -> HtsResult<bool> {
        Ok(self.selection.addAnnot(name))
    }
    fn annotateGenotype(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        gt: &JObject,
        builder: &JObject,
        jumbo: bool,
    ) -> HtsResult<()> {
        self.selection.annotateGenotype(env, name, vc, gt, builder, jumbo)
    }
    fn annotateInfo(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        mode: crate::variant_annotator_engine::InfoMode,
    ) -> HtsResult<JObject<'j>> {
        use crate::variant_annotator_engine::InfoMode;
        match (name, mode) {
            ("ReferenceBases", InfoMode::Standard) => crate::reference_bases::annotateContext(env, self.reference, vc),
            ("TandemRepeat", InfoMode::Standard) => crate::tandem_repeat::annotate(env, self.reference, vc),
            (_, InfoMode::Standard) if self.flow.contains(name) => {
                self.flow.annotate(env, name, self.reference, vc)
            }
            _ => self.selection.annotateInfo(env, name, vc, mode),
        }
    }
}
impl<'j> GermlineCalls<'j> for GermlineLocus<'_, '_> {
    fn calculateGenotypes(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        forceOutput: bool,
    ) -> HtsResult<JObject<'j>> {
        self.callers
            .calculateGenotypes(env, vc, forceOutput, self.spanning)
    }
    fn finalizeAnnotations(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        originalVC: &JObject,
    ) -> HtsResult<JObject<'j>> {
        self.annotations
            .finalizeAnnotations(env, vc, originalVC, |_, name, _, _| Err(unavailable(name)))
    }
    fn annotateContext(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        reference: &mut ReferenceContext<'_, 'j>,
        selection: AnnotationSelection,
    ) -> HtsResult<JObject<'j>> {
        if matches!(selection, AnnotationSelection::HomRef)
            && self.annotations.canReuseCleanHomRef()
        {
            return Ok(env.new_local_ref(vc)?);
        }
        self.annotations.annotateContextWithFeatures(
            env,
            vc,
            self.features,
            Some(self.loc),
            &mut GermlineAnnotations { selection, reference, flow: &self.annotations.flowAnnotations },
        )
    }
}

/// Engine state retained in the outer JNI frame for a germline traversal.
pub(crate) struct InitializedEngine<'j> {
    pub(crate) genotyping: GenotypeCallers,
    pub(crate) requestedReducibleKeys: JObject<'j>,
    pub(crate) outputHeader: JObject<'j>,
    pub(crate) keepSB: bool,
    pub(crate) dontUseDragstrPriors: bool,
}

pub(crate) fn initialize<'j>(
    env: &mut JNIEnv<'j>,
    args: &crate::genotype_gvcfs::GermlineArguments,
    annotationEngine: &mut crate::variant_annotator_engine::VariantAnnotatorEngine,
    inputVCFHeader: &JObject,
    defaultToolVCFHeaderLines: &JObject,
    writer: &impl crate::genotype_gvcfs::GenotypeWriter,
) -> HtsResult<InitializedEngine<'j>> {
    let keepSB = args.plugin.getResolvedInstances().any(|name| name == "StrandBiasBySample");
    let sampleNameSet = env.call_method(inputVCFHeader, "getGenotypeSamples", "()Ljava/util/List;", &[])?.l()?;
    let mut genotyping = GenotypeCallers::fromAnnotations(env, args.genotypeArgs, annotationEngine)?;
    // The traversal owns the merged genotypes throughout inference. Never
    // enable this for caller-supplied VCs or a mutable likelihood array.
    genotyping.genotypingEngine.operations.privateMerged = true;
    genotyping.forceOutputGenotypingEngine.operations.privateMerged = true;
    let requestedReducibleKeys = env.new_object("java/util/HashSet", "()V", &[])?;
    for key in annotationEngine.requestedReducibleKeys() {
        let name = env.auto_local(env.new_string(*key)?);
        env.call_method(&requestedReducibleKeys, "add", "(Ljava/lang/Object;)Z", &[(&*name).into()])?;
    }
    let params = WriterParameters {
        inputVCFHeader,
        sampleNameSet: &sampleNameSet,
        defaultToolVCFHeaderLines,
        keepCombined: args.keepCombined,
        dbsnp: args.dbSNP.is_some(),
        annotateNumberOfAllelesDiscovered: args.genotypeArgs.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED,
    };
    let mut outputHeader = JObject::null();
    setupVCFWriter(
        env, &params, &mut Default::default(), writer,
        |env, raw| annotationEngine.getVCFAnnotationDescriptions(env, raw),
        &mut outputHeader,
    )?;
    Ok(InitializedEngine {
        genotyping,
        requestedReducibleKeys,
        outputHeader,
        keepSB,
        dontUseDragstrPriors: args.genotypeArgs.dontUseDragstrPriors,
    })
}

fn engineSite(method: &'static str, line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsEngine",
        method, "GenotypeGVCFsEngine.java", line,
    )
}

fn regenotypeSomaticVC<'j>(
    env: &mut JNIEnv<'j>,
    originalVC: JObject<'j>,
    includeNonVariants: bool,
    outputHeader: &JObject,
    thresholds: SomaticThresholds,
    maxAltAlleles: i32,
) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(&originalVC)?;
    if invoke!(env, &originalVC, "isVariant", "()Z", &[])?.z()? && hasDepth(env, &originalVC)? {
        callSomaticGenotypes(env, &originalVC, outputHeader, thresholds, maxAltAlleles)
            .map_err(|e| engineSite("regenotypeSomaticVC",260).propagates(env,e))
    } else if includeNonVariants {
        Ok(originalVC)
    } else {
        Ok(JObject::null())
    }
}

fn somaticValue(values: Option<&[f64]>, i: usize, variable: &str) -> HtsResult<f64> {
    use crate::reference_types::Failure;
    let a=values.ok_or_else(||Failure(3,format!("java.lang.NullPointerException: Cannot load from double array because \"{variable}\" is null")))?;
    a.get(i).copied().ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                a.len()
            ),
        )
    })
}

fn callSomaticGenotypes<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    outputHeader: &JObject,
    thresholds: SomaticThresholds,
    maxAltAlleles: i32,
) -> HtsResult<JObject<'j>> {
    use crate::{
        allele_subsetting_utils::{
            filterToMaxNumberOfAltAllelesBasedOnScores, subsetSomaticAlleles,
        },
        gatk_vcf_constants::{
            SpanningDeletionAlleles, ALLELE_FRACTION_KEY, SOMATIC_QUALITY_KEY,
            TUMOR_LOG_10_ODDS_KEY,
        },
        variant_context_getters::getAttributeAsDoubleArray,
    };
    let SomaticThresholds {
        tlodThreshold,
        sqThreshold,
        afTolerance,
    } = thresholds;
    let newGenotypes = env.new_object("java/util/ArrayList", "()V", &[])?;
    let genotypes = getGenotypes(env, vc)?;
    let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let count = invoke!(env, &alleles, "size", "()I", &[])?.i()?;
    let mut perAlleleLikelihoodSums = vec![0.0; count as usize];
    let it = invoke!(env, &genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let sq = env.new_string(SOMATIC_QUALITY_KEY)?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(64, |env| -> HtsResult<()> {
            let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let gb = builder(env, &g)?;
            let hasSQ = invoke!(
                env,
                &g,
                "hasExtendedAttribute",
                "(Ljava/lang/String;)Z",
                &[(&sq).into()]
            )?
            .z()?;
            let (likelihoodKey, threshold) = if hasSQ {
                (SOMATIC_QUALITY_KEY, sqThreshold)
            } else {
                (TUMOR_LOG_10_ODDS_KEY, tlodThreshold)
            };
            let likelihoodArray = getAttributeAsDoubleArray(env, &g, likelihoodKey, 0.0)?;
            let variantAFArray = getAttributeAsDoubleArray(env, &g, ALLELE_FRACTION_KEY, 0.0)?;
            let mut variantAFtotal = 0.0;
            let calledAlleles = env.new_object("java/util/ArrayList", "()V", &[])?;
            for (i, sum) in perAlleleLikelihoodSums.iter_mut().skip(1).enumerate() {
                variantAFtotal += somaticValue(variantAFArray.as_deref(), i, "variantAFArray")?;
                let lod = somaticValue(likelihoodArray.as_deref(), i, "likelihoodArray")?;
                if lod > threshold {
                    let alt = invoke!(
                        env,
                        vc,
                        "getAlternateAllele",
                        "(I)Lhtsjdk/variant/variantcontext/Allele;",
                        &[(i as i32).into()]
                    )?
                    .l()?;
                    invoke!(
                        env,
                        &calledAlleles,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&alt).into()]
                    )?;
                    *sum += lod;
                    env.delete_local_ref(alt)?;
                }
            }
            if variantAFtotal < 1.0 - afTolerance
                && (!invoke!(env, &g, "hasAD", "()Z", &[])?.z()? || {
                    let ad =
                        jni::objects::JIntArray::from(invoke!(env, &g, "getAD", "()[I", &[])?.l()?);
                    let mut first = [0];
                    env.get_int_array_region(&ad, 0, &mut first)?;
                    first[0] > 0
                })
            {
                let reference = invoke!(
                    env,
                    vc,
                    "getReference",
                    "()Lhtsjdk/variant/variantcontext/Allele;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    &calledAlleles,
                    "add",
                    "(ILjava/lang/Object;)V",
                    &[0.into(), (&reference).into()]
                )?;
            }
            invoke!(
                env,
                &gb,
                "alleles",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&calledAlleles).into()]
            )?;
            let gt = make(env, &gb)?;
            invoke!(
                env,
                &newGenotypes,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&gt).into()]
            )?;
            Ok(())
        })?;
    }
    let builder = variantBuilder(env, vc)?;
    setGenotypes(env, &builder, &newGenotypes)?;
    let regenotypedVC = buildVariant(env, &builder)?;
    let mut keep = env.new_object("java/util/ArrayList", "(I)V", &[(count - 1).into()])?;
    let reference = invoke!(
        env,
        vc,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
        &[]
    )?
    .l()?;
    invoke!(
        env,
        &keep,
        "add",
        "(Ljava/lang/Object;)Z",
        &[(&reference).into()]
    )?;
    // Java Math.min propagates a NaN even if the other operand is finite.
    let minThreshold = if tlodThreshold.is_nan() || sqThreshold.is_nan() {
        f64::NAN
    } else {
        tlodThreshold.min(sqThreshold)
    };
    for (i, &sum) in perAlleleLikelihoodSums.iter().enumerate().skip(1) {
        if sum > minThreshold {
            let alt = invoke!(
                env,
                vc,
                "getAlternateAllele",
                "(I)Lhtsjdk/variant/variantcontext/Allele;",
                &[((i - 1) as i32).into()]
            )?
            .l()?;
            invoke!(env, &keep, "add", "(Ljava/lang/Object;)Z", &[(&alt).into()])?;
            env.delete_local_ref(alt)?;
        }
    }
    // The original passes the uncompressed score array alongside the reduced
    // list. Keep the same indexes even after low-scoring alleles disappear.
    if count - 1 > maxAltAlleles {
        keep = filterToMaxNumberOfAltAllelesBasedOnScores(
            env,
            maxAltAlleles,
            &keep,
            &perAlleleLikelihoodSums,
        )?;
    }
    let n = invoke!(env, &keep, "size", "()I", &[])?.i()?;
    if n == 1 {
        return Ok(JObject::null());
    }
    if n == count {
        return Ok(regenotypedVC);
    }
    let orig = invoke!(env, &regenotypedVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let mut indices = Vec::with_capacity(n as usize);
    for i in 0..n {
        let a = invoke!(env, &keep, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        indices.push(
            invoke!(
                env,
                &orig,
                "indexOf",
                "(Ljava/lang/Object;)I",
                &[(&a).into()]
            )?
            .i()?,
        );
        env.delete_local_ref(a)?;
    }
    let gs = getGenotypes(env, &regenotypedVC)?;
    let reduced = subsetSomaticAlleles(env, outputHeader, &gs, &keep, &indices)
        .map_err(|e| engineSite("callSomaticGenotypes",342).propagates(env,e))?;
    invoke!(
        env,
        &builder,
        "alleles",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[(&keep).into()]
    )?;
    invoke!(env,&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&reduced).into()])?;
    let subsetVC = buildVariant(env, &builder)?;
    let trimmed = crate::gatk_variant_context_utils::trimAlleles(env, &subsetVC, true, true)?;
    let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
    let deletions = SpanningDeletionAlleles::new(env, &class)?;
    if crate::gatk_variant_context_utils::isProperlyPolymorphic(env, &trimmed, &deletions)? {
        Ok(trimmed)
    } else {
        Ok(JObject::null())
    }
}

#[cfg(feature = "jdk-math")]
impl Caller {
    pub(crate) fn alleleFrequencyCalculator(&self) -> &AlleleFrequencyCalculator {
        &self.operations.alleleFrequencyCalculator
    }
}
