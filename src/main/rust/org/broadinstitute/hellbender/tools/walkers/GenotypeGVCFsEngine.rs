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

pub fn parseInt(env: &mut JNIEnv, attribute: &JObject) -> Result<i32> {
    if !attribute.is_null() {
        if env.is_instance_of(attribute, "java/lang/String")? {
            return env
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[attribute.into()],
                )?
                .i();
        }
        if env.is_instance_of(attribute, "java/lang/Number")? {
            return env.call_method(attribute, "intValue", "()I", &[])?.i();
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

pub(crate) fn set_alleles(
    env: &mut JNIEnv,
    builder: &JObject,
    old: &JObject,
    reference: Option<&JObject>,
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
    let copies = env
        .call_static_method(
            "java/util/Collections",
            "nCopies",
            "(ILjava/lang/Object;)Ljava/util/List;",
            &[ploidy.into(), (&allele).into()],
        )?
        .l()?;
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
    transform(env, &oldGTs, list, |env, old| {
        let extended = invoke!(env, old, "getExtendedAttributes", "()Ljava/util/Map;", &[])?.l()?;
        let attrs = env.new_object(
            "java/util/HashMap",
            "(Ljava/util/Map;)V",
            &[(&extended).into()],
        )?;
        let builder = builder(env, old)?;
        let mut depth = if invoke!(env, old, "hasDP", "()Z", &[])?.z()? {
            invoke!(env, old, "getDP", "()I", &[])?.i()?
        } else {
            0
        };
        if invoke!(
            env,
            old,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&min_dp).into()],
        )?
        .z()?
        {
            let value = invoke!(
                env,
                old,
                "getAnyAttribute",
                "(Ljava/lang/String;)Ljava/lang/Object;",
                &[(&min_dp).into()],
            )?
            .l()?;
            depth = parseInt(env, &value)?;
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
        if createRefGTs {
            const UNSET: &str = "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;";
            if depth > 0 && invoke!(env, old, "hasGQ", "()Z", &[])?.z()? {
                let confident = invoke!(env, old, "getGQ", "()I", &[])?.i()? > 0;
                set_alleles(env, &builder, old, confident.then_some(vc))?;
                env.call_method(&builder, "noGQ", UNSET, &[])?;
                let gq = invoke!(env, old, "getGQ", "()I", &[])?.i()?;
                let boxed = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[gq.into()],
                    )?
                    .l()?;
                put(env, &attrs, REFERENCE_GENOTYPE_QUALITY, &boxed)?;
            } else {
                set_alleles(env, &builder, old, None)?;
                let cleared = env.call_method(&builder, "noGQ", UNSET, &[])?.l()?;
                env.call_method(cleared, "noDP", UNSET, &[])?;
            }
            env.call_method(&builder, "noPL", UNSET, &[])?;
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

pub fn excludeFromAnnotations(env: &mut JNIEnv, oldGT: &JObject) -> Result<bool> {
    use jni::signature::{Primitive, ReturnType};
    let ids = GenotypeMethods::resolve(env, oldGT)?;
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
    vcfWriter: &JObject,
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
    env.call_method(
        vcfWriter,
        "writeHeader",
        "(Lhtsjdk/variant/vcf/VCFHeader;)V",
        &[(&*outputHeader).into()],
    )?;
    Ok(())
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
    let radius = match settings.dragStrMaximumLength {
        Some(maximum) if !settings.dontUseDragstrPriors => maximum,
        _ => 10,
    };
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
    let iter = env
        .call_method(
            preProcessedVariants,
            "iterator",
            "()Ljava/util/Iterator;",
            &[],
        )?
        .l()?;
    let matchingStart = env.new_object("java/util/ArrayList", "()V", &[])?;
    while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
        let vc = env
            .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
            .l()?;
        let vc = env.auto_local(vc);
        if env.call_method(&vc, "getStart", "()I", &[])?.i()? == loc.getStart() {
            env.call_method(
                &matchingStart,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*vc).into()],
            )?;
        }
    }
    match env.call_method(&matchingStart, "size", "()I", &[])?.i()? {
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
    let result = if invoke!(env, &originalVC, "isVariant", "()Z", &[])?.z()?
        && hasDepth(env, &originalVC)?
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
        let annotated = ops.annotateContext(env, &masked, reference, AnnotationSelection::All)?;
        let b = variantBuilder(env, &annotated)?;
        let clean = cleanupGenotypeAnnotations(env, &annotated, false, keepSB)?;
        let b = setGenotypes(env, &b, &clean)?;
        Ok(buildVariant(env, &b)?)
    } else if includeNonVariants {
        let b = variantBuilder(env, &result)?;
        let clean = cleanupGenotypeAnnotations(env, &result, true, false)?;
        let b = setGenotypes(env, &b, &clean)?;
        let preannotated = buildVariant(env, &b)?;
        ops.annotateContext(env, &preannotated, reference, AnnotationSelection::HomRef)
    } else {
        Ok(JObject::null())
    }
}
