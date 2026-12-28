//! Reblocking of hom-ref and variant records in a single-sample GVCF.
#![allow(non_snake_case)]
#[cfg(not(feature = "htsjdk-jni"))]
#[path = "ReblockGVCF/native.rs"]
pub(crate) mod native;
#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) use native::isHomRefBlock;

#[path = "ReblockGVCF/cli.rs"]
#[cfg(feature = "htsjdk-jni")]
pub mod cli;
#[cfg(feature = "htsjdk-jni")]
use crate::{instance_method::invoke, reference_types::HtsResult};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
pub fn isHomRefBlock(env: &mut JNIEnv, result: &JObject) -> HtsResult<bool> {
    let alts = invoke!(
        env,
        result,
        "getAlternateAlleles",
        "()Ljava/util/List;",
        &[]
    )?
    .l()?;
    if invoke!(env, alts, "size", "()I", &[])?.i()? != 1 {
        return Ok(false);
    }
    let alt = invoke!(
        env,
        result,
        "getAlternateAllele",
        "(I)Lhtsjdk/variant/variantcontext/Allele;",
        &[0.into()]
    )?
    .l()?;
    let nr = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NON_REF_ALLELE",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    Ok(invoke!(env, alt, "equals", "(Ljava/lang/Object;)Z", &[(&nr).into()])?.z()?)
}

#[cfg(feature = "htsjdk-jni")]
use crate::{
    allele_subsetting_utils::{self as sub, subset},
    cached_reference::CachingIndexedFastaSequenceFile as Reference,
    default_gatk_variant_annotation_argument_collection::DefaultGATKVariantAnnotationArgumentCollection as AnnotationArgs,
    gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor as Descriptor,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines::GATKVCFHeaderLines,
    gvcf_block::{boxed, genotype},
    reblocking_gvcf_block_combiner::{
        genotypeBuilder, make, makeGT, vcBuilder, ReblockingGVCFBlockCombiner as Combiner,
    },
    reblocking_gvcf_writer::ReblockingGVCFWriter as Writer,
    reblocking_options::ReblockingOptions,
    reference_types::{text, Failure},
    variant_annotator_engine::VariantAnnotatorEngine as Engine,
};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::{JIntArray, JString};
#[cfg(feature = "htsjdk-jni")]
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.variantutils.ReblockGVCF";
#[cfg(feature = "htsjdk-jni")]
const REMOVE: &[&str] = &[
    crate::gvcf_writer::GVCF_BLOCK,
    HAPLOTYPE_SCORE_KEY,
    INBREEDING_COEFFICIENT_KEY,
    MLE_ALLELE_COUNT_KEY,
    MLE_ALLELE_FREQUENCY_KEY,
    EXCESS_HET_KEY,
    AS_INBREEDING_COEFFICIENT_KEY,
    DOWNSAMPLED_KEY,
];
#[cfg(feature = "htsjdk-jni")]
const AL: &str = "htsjdk/variant/variantcontext/Allele";
#[cfg(feature = "htsjdk-jni")]
const GL: &str = "htsjdk/variant/variantcontext/GenotypeLikelihoods";
#[cfg(feature = "htsjdk-jni")]
const GB: &str = "htsjdk/variant/variantcontext/GenotypeBuilder";
#[cfg(feature = "htsjdk-jni")]
const VC: &str = "htsjdk/variant/variantcontext/VariantContext";
#[cfg(feature = "htsjdk-jni")]
const VCB: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
#[cfg(feature = "htsjdk-jni")]
const STANDARD: &str = "htsjdk/variant/vcf/VCFStandardHeaderLines";

#[path = "ReblockGVCF/annotations.rs"]
#[cfg(feature = "htsjdk-jni")]
mod annotations;
#[path = "ReblockGVCF/genotypes.rs"]
#[cfg(feature = "htsjdk-jni")]
mod genotypes;
#[path = "ReblockGVCF/header.rs"]
#[cfg(feature = "htsjdk-jni")]
mod header;
#[path = "ReblockGVCF/variants.rs"]
#[cfg(feature = "htsjdk-jni")]
mod variants;
#[cfg(feature = "htsjdk-jni")]
use genotypes::*;

/// Inputs to reblocking and optional single-sample regenotyping.
#[derive(Default)]
pub struct Options {
    pub dropLowQuals: bool,
    pub genotypeArgs:
        crate::genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection<
            'static,
        >,
    pub floorBlocks: bool,
    pub rgqThreshold: f64,
    pub treeScoreThreshold: f64,
    pub annotationsToKeep: Vec<String>,
    pub formatAnnotationsToRemove: Vec<String>,
    pub doQualApprox: bool,
    pub allowMissingHomRefData: bool,
    pub keepAllAlts: bool,
    pub keepFilters: bool,
    pub addFiltersToFormatField: bool,
    pub posteriorsKey: Option<String>,
}
pub const DEFAULT_GQ_BANDS: &[i32] = &[20, 100];

#[cfg(feature = "htsjdk-jni")]
pub struct ReblockGVCF<'r> {
    vcfWriter: Writer<'r>,
    annotationEngine: Engine,
    genotypingEngine: crate::haplotype_caller_genotyping_engine::HaplotypeCallerGenotypingEngine,
    options: Options,
    alleleBasedLengthAnnots: Vec<String>,
}
pub fn useVariantAnnotations() -> bool {
    true
}
pub fn requiresReference() -> bool {
    true
}
pub fn getDefaultVariantAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation", "AS_StandardAnnotation"]
}

#[cfg(feature = "htsjdk-jni")]
fn user(msg: String) -> Failure {
    Failure(2, msg).with_java_trace(
        "org.broadinstitute.hellbender.exceptions.UserException",
        &[],
    )
}
#[cfg(feature = "htsjdk-jni")]
fn bad(msg: String) -> Failure {
    Failure(2, format!("Bad input: {msg}")).with_java_trace(
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        &[],
    )
}
#[cfg(feature = "htsjdk-jni")]
fn warn(e: &mut JNIEnv, msg: &str) -> HtsResult<()> {
    crate::logging_utils::log(e, OWNER, "warn", msg)
}
#[cfg(feature = "htsjdk-jni")]
fn pos(e: &mut JNIEnv, v: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, v, "getStart", "()I", &[])?.i()?)
}
#[cfg(feature = "htsjdk-jni")]
fn end(e: &mut JNIEnv, v: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, v, "getEnd", "()I", &[])?.i()?)
}
#[cfg(feature = "htsjdk-jni")]
fn array<'j>(e: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(e.new_object("java/util/ArrayList", "()V", &[])?)
}
#[cfg(feature = "htsjdk-jni")]
fn add(e: &mut JNIEnv, l: &JObject, x: &JObject) -> HtsResult<()> {
    invoke!(e, l, "add", "(Ljava/lang/Object;)Z", &[x.into()])?;
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn pair<'j>(e: &mut JNIEnv<'j>, x: &JObject, y: &JObject) -> HtsResult<JObject<'j>> {
    let l = array(e)?;
    add(e, &l, x)?;
    add(e, &l, y)?;
    Ok(l)
}
#[cfg(feature = "htsjdk-jni")]
fn map<'j>(e: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(e.new_object("java/util/LinkedHashMap", "()V", &[])?)
}
#[cfg(feature = "htsjdk-jni")]
fn size(e: &mut JNIEnv, l: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, l, "size", "()I", &[])?.i()?)
}
#[cfg(feature = "htsjdk-jni")]
fn get<'j>(e: &mut JNIEnv<'j>, l: &JObject, i: i32) -> HtsResult<JObject<'j>> {
    Ok(invoke!(e, l, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn contains(e: &mut JNIEnv, l: &JObject, a: &JObject) -> HtsResult<bool> {
    Ok(invoke!(e, l, "contains", "(Ljava/lang/Object;)Z", &[a.into()])?.z()?)
}
#[cfg(feature = "htsjdk-jni")]
fn each(
    e: &mut JNIEnv,
    l: &JObject,
    mut f: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    let it = invoke!(e, l, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(e, &it, "hasNext", "()Z", &[])?.z()? {
        e.with_local_frame(20, |e| {
            let x = invoke!(e, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            f(e, &x)
        })?;
    }
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn allele<'j>(e: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
    Ok(
        e.get_static_field(AL, name, "Lhtsjdk/variant/variantcontext/Allele;")?
            .l()?,
    )
}
#[cfg(feature = "htsjdk-jni")]
fn nr<'j>(e: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    allele(e, "NON_REF_ALLELE")
}
#[cfg(feature = "htsjdk-jni")]
fn alleles<'j>(e: &mut JNIEnv<'j>, o: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(e, o, "getAlleles", "()Ljava/util/List;", &[])?.l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn alts<'j>(e: &mut JNIEnv<'j>, o: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(e, o, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn reference<'j>(e: &mut JNIEnv<'j>, v: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        e,
        v,
        "getReference",
        "()Lhtsjdk/variant/variantcontext/Allele;",
        &[]
    )?
    .l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn setGT(e: &mut JNIEnv, b: &JObject, g: &JObject) -> HtsResult<()> {
    let a = e.new_object_array(1, "htsjdk/variant/variantcontext/Genotype", g)?;
    invoke!(e,b,"genotypes","([Lhtsjdk/variant/variantcontext/Genotype;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&a).into()])?;
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn setAlleles(e: &mut JNIEnv, b: &JObject, l: &JObject) -> HtsResult<()> {
    invoke!(
        e,
        b,
        "alleles",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[l.into()]
    )?;
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn put(e: &mut JNIEnv, m: &JObject, k: &str, a: &JObject) -> HtsResult<()> {
    let key = e.new_string(k)?;
    invoke!(
        e,
        m,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&key).into(), a.into()]
    )?;
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn putInt(e: &mut JNIEnv, m: &JObject, k: &str, n: i32) -> HtsResult<()> {
    let a = boxed(e, n)?;
    put(e, m, k, &a)
}
#[cfg(feature = "htsjdk-jni")]
fn setAttrs(e: &mut JNIEnv, b: &JObject, m: &JObject) -> HtsResult<()> {
    invoke!(
        e,
        b,
        "attributes",
        "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[m.into()]
    )?;
    Ok(())
}
#[cfg(feature = "htsjdk-jni")]
fn has(e: &mut JNIEnv, v: &JObject, k: &str) -> HtsResult<bool> {
    let k = e.new_string(k)?;
    Ok(invoke!(
        e,
        v,
        "hasAttribute",
        "(Ljava/lang/String;)Z",
        &[(&k).into()]
    )?
    .z()?)
}
#[cfg(feature = "htsjdk-jni")]
fn attrDouble(e: &mut JNIEnv, v: &JObject, k: &str, default: f64) -> HtsResult<f64> {
    let k = e.new_string(k)?;
    Ok(invoke!(
        e,
        v,
        "getAttributeAsDouble",
        "(Ljava/lang/String;D)D",
        &[(&k).into(), default.into()]
    )?
    .d()?)
}
#[cfg(feature = "htsjdk-jni")]
fn depth(e: &mut JNIEnv, v: &JObject) -> HtsResult<i32> {
    let k = e.new_string("DP")?;
    Ok(invoke!(
        e,
        v,
        "getAttributeAsInt",
        "(Ljava/lang/String;I)I",
        &[(&k).into(), 0.into()]
    )?
    .i()?)
}
#[cfg(feature = "htsjdk-jni")]
fn round(e: &mut JNIEnv, x: f64) -> HtsResult<i32> {
    Ok(
        e.call_static_method("java/lang/Math", "round", "(D)J", &[x.into()])?
            .j()? as i32,
    )
}
#[cfg(feature = "htsjdk-jni")]
impl ReblockGVCF<'_> {
    fn createGenotypingEngine(
        e: &mut JNIEnv,
        options: &Options,
    ) -> HtsResult<crate::haplotype_caller_genotyping_engine::HaplotypeCallerGenotypingEngine> {
        let mut args = options.genotypeArgs.clone();
        if !options.dropLowQuals {
            args.standardConfidenceForCalling = 0.0;
        }
        crate::haplotype_caller_genotyping_engine::HaplotypeCallerGenotypingEngine::forGVCF(
            e, &args,
        )
    }
    pub fn apply(&mut self, e: &mut JNIEnv, variant: &JObject) -> HtsResult<()> {
        e.with_local_frame(160,|e|{
 let nonref=nr(e)?;
 if !invoke!(e,variant,"hasAllele","(Lhtsjdk/variant/variantcontext/Allele;)Z",&[(&nonref).into()])?.z()?{
 let err=user(format!("Variant Context at {}:{} does not contain a <NON-REF> allele. This tool is only intended for use with GVCFs.",text(e,variant,"getContig")?,pos(e,variant)?));
 return Err(err.with_java_trace("org.broadinstitute.hellbender.exceptions.UserException",&[crate::java_stack_trace::Site::new(OWNER,"apply","ReblockGVCF.java",341)]));
 }
 if !self.options.formatAnnotationsToRemove.is_empty(){let vc=self.removeVCFFormatAnnotations(e,variant)?;self.regenotypeVC(e,&vc)}else{self.regenotypeVC(e,variant)}
 })
    }
    fn removeVCFFormatAnnotations<'j>(
        &self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let g = genotype(e, v)?;
        let attrs = invoke!(e, &g, "getExtendedAttributes", "()Ljava/util/Map;", &[])?.l()?;
        if invoke!(e, &attrs, "isEmpty", "()Z", &[])?.z()? {
            return Ok(e.new_local_ref(v)?);
        }
        for name in &self.options.formatAnnotationsToRemove {
            let k = e.new_string(name)?;
            invoke!(
                e,
                &attrs,
                "remove",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&k).into()]
            )?;
        }
        let gb = genotypeBuilder(e, &g)?;
        invoke!(
            e,
            &gb,
            "noAttributes",
            "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[]
        )?;
        invoke!(
            e,
            &gb,
            "attributes",
            "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&attrs).into()]
        )?;
        let gt = makeGT(e, &gb)?;
        let b = vcBuilder(e, v)?;
        setGT(e, &b, &gt)?;
        make(e, &b)
    }
    fn overlappingEnd(&self, e: &mut JNIEnv, v: &JObject) -> HtsResult<Option<i32>> {
        if let Some(x) = self.vcfWriter.getVcfOutputEnd()? {
            if text(e, v, "getContig")? == x.getContig() {
                return Ok(Some(x.getEnd()));
            }
        }
        Ok(None)
    }
    fn regenotypeVC(&mut self, e: &mut JNIEnv, v: &JObject) -> HtsResult<()> {
        if isHomRefBlock(e, v)? {
            if let Some(last) = self.overlappingEnd(e, v)? {
                if end(e, v)? <= last {
                    return Ok(());
                }
            }
            let g = genotype(e, v)?;
            if self.options.dropLowQuals
                && (!invoke!(e, &g, "hasGQ", "()Z", &[])?.z()?
                    || f64::from(invoke!(e, &g, "getGQ", "()I", &[])?.i()?)
                        < self.options.rgqThreshold
                    || invoke!(e, &g, "getGQ", "()I", &[])?.i()? == 0)
            {
                return Ok(());
            }
            if !invoke!(e, &g, "hasPL", "()Z", &[])?.z()? {
                if invoke!(e, &g, "hasGQ", "()Z", &[])?.z()? {
                    let msg=format!("PL is missing for hom ref genotype at at least one position for sample {}: {}:{}.  Using GQ to determine quality.",text(e,&g,"getSampleName")?,text(e,v,"getContig")?,pos(e,v)?);
                    warn(e, &msg)?;
                    self.vcfWriter.add(e, v)?;
                } else {
                    let msg=format!("Homozygous reference genotypes must contain GQ or PL. Both are missing for hom ref genotype at {}:{}",text(e,v,"getContig")?,pos(e,v)?);
                    if !self.options.allowMissingHomRefData {
                        return Err(bad(msg));
                    }
                    warn(e, &msg)?;
                    let b = vcBuilder(e, v)?;
                    let gb = genotypeBuilder(e, &g)?;
                    setGQ(e, &gb, 0)?;
                    setPL(e, &gb, &[0, 0, 0])?;
                    let gt = makeGT(e, &gb)?;
                    setGT(e, &b, &gt)?;
                    let x = make(e, &b)?;
                    self.vcfWriter.add(e, &x)?;
                }
            }
            // Upstream also submits the original after handling an absent PL.
            return self.vcfWriter.add(e, v);
        }
        let updated;
        let v = if self.options.dropLowQuals
            && depth(e, v)? > 0
            && !self.isMonomorphicCallWithAlts(e, v)?
        {
            let called = self
                .genotypingEngine
                .calculateGenotypes(e, v)
                .map_err(|err| {
                    let site = |method, line| {
                        crate::java_stack_trace::Site::new(OWNER, method, "ReblockGVCF.java", line)
                    };
                    site("apply", 344).native(site("regenotypeVC", 416).native(err))
                })?;
            if called.is_null() {
                return Ok(());
            }
            let builder = vcBuilder(e, &called)?;
            let annotations = self.subsetAnnotationsIfNecessary(e, v, &called)?;
            setAttrs(e, &builder, &annotations)?;
            updated = make(e, &builder)?;
            &updated
        } else {
            v
        };
        if self.shouldBeReblocked(e, v)? {
            if let Some(last) = self.overlappingEnd(e, v)? {
                if end(e, v)? <= last {
                    return Ok(());
                }
            }
            self.addLow(e, v)
        } else {
            let x = self.cleanUpHighQualityVariant(e, v)?;
            self.vcfWriter.add(e, &x)
        }
    }
    fn addLow(&mut self, e: &mut JNIEnv, v: &JObject) -> HtsResult<()> {
        let b = self.lowQualVariantToGQ0HomRef(e, v)?;
        if !b.is_null() {
            let x = make(e, &b)?;
            self.vcfWriter.add(e, &x)?
        }
        Ok(())
    }
    pub fn closeTool(&mut self, e: &mut JNIEnv) -> HtsResult<()> {
        self.vcfWriter.close(e)
    }
}

#[cfg(feature = "htsjdk-jni")]
pub use header::{defaultAnnotations, Inputs};

#[cfg(feature = "htsjdk-jni")]
impl crate::variant_walker::VariantWalker for ReblockGVCF<'_> {
    fn apply(
        &mut self,
        e: &mut JNIEnv,
        v: &JObject,
        _: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<()> {
        self.apply(e, v)
    }
}
#[cfg(feature = "htsjdk-jni")]
impl ReblockGVCF<'_> {
    pub fn traverse(
        &mut self,
        e: &mut JNIEnv,
        variants: &JObject,
        update: impl FnMut(&mut JNIEnv, &crate::simple_interval::SimpleInterval) -> HtsResult<()>,
    ) -> HtsResult<()> {
        crate::multi_variant_walker::traverse(self, e, variants, update)
    }
}
