//! Annotation construction and VCF descriptions for GenotypeGVCFs.
//! Its comparison feature inputs and requested expressions are empty.
#![allow(non_snake_case)]
use crate::{
    gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    gatk_vcf_header_lines::GATKVCFHeaderLines,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::collections::BTreeSet;

#[derive(Clone, Copy)]
enum Kind {
    Info,
    Format,
    JumboInfo,
    JumboFormat,
}
use Kind::*;

struct Annotation {
    name: &'static str,
    kind: Kind,
    keys: &'static [&'static str],
    raw: &'static [&'static str],
}

// Unlike Barclay group discovery, instanceof includes inherited interfaces.
// Preserve each annotation's getKeyNames and getRawKeyNames order.
fn annotation(name: &'static str) -> HtsResult<Annotation> {
    let (kind, keys, raw): (Kind, &'static [&'static str], &'static [&'static str]) = match name {
        "AS_BaseQualityRankSumTest" => (Info, &["AS_BaseQRankSum"], &["AS_RAW_BaseQRankSum"]),
        "AS_FisherStrand" => (Info, &["AS_FS"], &["AS_SB_TABLE"]),
        "AS_InbreedingCoeff" => (Info, &["AS_InbreedingCoeff"], &[]),
        "AS_MappingQualityRankSumTest" => (Info, &["AS_MQRankSum"], &["AS_RAW_MQRankSum"]),
        "AS_QualByDepth" => (Info, &["AS_QD"], &["AS_QUALapprox", "AS_QUAL", "AS_VarDP"]),
        "AS_RMSMappingQuality" => (Info, &["AS_MQ"], &["AS_RAW_MQ"]),
        "AS_ReadPosRankSumTest" => (Info, &["AS_ReadPosRankSum"], &["AS_RAW_ReadPosRankSum"]),
        "AS_StrandBiasMutectAnnotation" => (Info, &["AS_SB_TABLE"], &[]),
        "AS_StrandOddsRatio" => (Info, &["AS_SOR"], &["AS_SB_TABLE"]),
        "AlleleFraction" => (Format, &["AF"], &[]),
        "AllelePseudoDepth" => (Format, &["DD", "DF"], &[]),
        "AssemblyComplexity" => (JumboInfo, &["HEC", "HAPCOMP", "HAPDOM"], &[]),
        "BaseQuality" => (Info, &["MBQ"], &[]),
        "BaseQualityHistogram" => (Info, &["BQHIST"], &[]),
        "BaseQualityRankSumTest" => (Info, &["BaseQRankSum"], &[]),
        "ChromosomeCounts" => (Info, &["AN", "AC", "AF"], &[]),
        "ClippingRankSumTest" => (Info, &["ClippingRankSum"], &[]),
        "CountNs" => (Info, &["NCount"], &[]),
        "Coverage" => (Info, &["DP"], &[]),
        "CycleSkipStatus" => (Info, &["X_CSS"], &[]),
        "DepthPerAlleleBySample" => (Format, &["AD"], &[]),
        "DepthPerSampleHC" => (Format, &["DP"], &[]),
        "ExcessHet" => (Info, &["ExcessHet"], &[]),
        "FisherStrand" => (Info, &["FS"], &[]),
        "FragmentDepthPerAlleleBySample" => (JumboFormat, &["FAD"], &[]),
        "FragmentLength" => (Info, &["MFRL"], &[]),
        "GcContent" => (Info, &["X_GCC"], &[]),
        "GenotypeSummaries" => (Info, &["NCC", "GQ_MEAN", "GQ_STDDEV"], &[]),
        "HaplotypeFilteringAnnotation" => (JumboInfo, &["ASSEMBLED_HAPS", "FILTERED_HAPS"], &[]),
        "HmerIndelLength" => (Info, &["X_HIL"], &[]),
        "HmerIndelNuc" => (Info, &["X_HIN"], &[]),
        "HmerMotifs" => (Info, &["X_LM", "X_RM"], &[]),
        "InbreedingCoeff" => (Info, &["InbreedingCoeff"], &[]),
        "IndelClassify" => (Info, &["X_IC"], &[]),
        "IndelLength" => (Info, &["X_IL"], &[]),
        "LikelihoodRankSumTest" => (Info, &["LikelihoodRankSum"], &[]),
        "MappingQuality" => (Info, &["MMQ"], &[]),
        "MappingQualityRankSumTest" => (Info, &["MQRankSum"], &[]),
        "MappingQualityZero" => (Info, &["MQ0"], &[]),
        "OrientationBiasReadCounts" => (JumboFormat, &["F1R2", "F2R1"], &[]),
        "OriginalAlignment" => (Info, &["OCM"], &[]),
        "PossibleDeNovo" => (Info, &["hiConfDeNovo", "loConfDeNovo"], &[]),
        "QualByDepth" => (Info, &["QD"], &[]),
        "RMSMappingQuality" => (Info, &["MQ", "RAW_MQandDP"], &["RAW_MQandDP"]),
        "RawGtCount" => (Info, &["RAW_GT_COUNT"], &["RAW_GT_COUNT"]),
        "ReadPosRankSumTest" => (Info, &["ReadPosRankSum"], &[]),
        "ReadPosition" => (Info, &["MPOS"], &[]),
        "ReferenceBases" => (Info, &["REF_BASES"], &[]),
        "SampleList" => (Info, &["Samples"], &[]),
        "StrandBiasBySample" => (Format, &["SB"], &[]),
        "StrandOddsRatio" => (Info, &["SOR"], &[]),
        "TandemRepeat" => (Info, &["STR", "RU", "RPA"], &[]),
        "TransmittedSingleton" => (
            Info,
            &["transmittedSingleton", "nonTransmittedSingleton"],
            &[],
        ),
        "UniqueAltReadCount" => (Info, &["AS_UNIQ_ALT_READ_COUNT"], &[]),
        "VariantType" => (Info, &["VARIANT_TYPE"], &[]),
        _ => return Err(Failure(3, format!("Unexpected annotation type: {name}"))),
    };
    Ok(Annotation {
        name,
        kind,
        keys,
        raw,
    })
}

pub struct VariantAnnotatorEngine {
    infoAnnotations: Vec<Annotation>,
    genotypeAnnotations: Vec<Annotation>,
    jumboInfoAnnotations: Vec<Annotation>,
    jumboGenotypeAnnotations: Vec<Annotation>,
    dbSNP: bool,
    pub useRawAnnotations: bool,
    pub keepRawCombinedAnnotations: bool,
    rawAnnotationsToKeep: Vec<&'static str>,
    reducibleKeys: Vec<&'static str>,
    registry: GATKVCFHeaderLines,
}

impl VariantAnnotatorEngine {
    pub fn new(
        plugin: &GATKAnnotationPluginDescriptor,
        dbSNP: bool,
        useRaw: bool,
        keepCombined: bool,
        rawAnnotationsToKeep: &BTreeSet<&'static str>,
    ) -> HtsResult<Self> {
        let mut engine = Self {
            infoAnnotations: Vec::new(),
            genotypeAnnotations: Vec::new(),
            jumboInfoAnnotations: Vec::new(),
            jumboGenotypeAnnotations: Vec::new(),
            dbSNP,
            useRawAnnotations: useRaw,
            keepRawCombinedAnnotations: keepCombined,
            rawAnnotationsToKeep: Vec::new(),
            reducibleKeys: Vec::new(),
            registry: Default::default(),
        };
        for name in crate::gatk_tool::makeVariantAnnotations(
            crate::genotype_gvcfs::useVariantAnnotations(),
            plugin,
        )? {
            let a = annotation(name)?;
            match a.kind {
                Info => engine.infoAnnotations.push(a),
                Format => engine.genotypeAnnotations.push(a),
                JumboInfo => engine.jumboInfoAnnotations.push(a),
                JumboFormat => engine.jumboGenotypeAnnotations.push(a),
            }
        }
        for name in rawAnnotationsToKeep {
            engine
                .rawAnnotationsToKeep
                .extend_from_slice(annotation(name)?.keys);
        }
        for a in &engine.infoAnnotations {
            for key in a.raw {
                if !engine.reducibleKeys.contains(key) {
                    engine.reducibleKeys.push(key);
                }
            }
        }
        Ok(engine)
    }
    pub fn getInfoAnnotations(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.infoAnnotations.iter().map(|a| a.name)
    }
    pub fn getGenotypeAnnotations(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.genotypeAnnotations.iter().map(|a| a.name)
    }
    pub fn getJumboInfoAnnotations(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.jumboInfoAnnotations.iter().map(|a| a.name)
    }
    pub fn getJumboGenotypeAnnotations(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.jumboGenotypeAnnotations.iter().map(|a| a.name)
    }
    pub fn hasInfoAnnotation(&self, name: &str) -> bool {
        self.getInfoAnnotations().any(|n| n == name)
    }
    pub fn isRequestedReducibleRawKey(&self, key: &str) -> bool {
        self.reducibleKeys.contains(&key)
    }
    pub fn rawAnnotationsToKeep(&self) -> &[&'static str] {
        &self.rawAnnotationsToKeep
    }

    /// GenotypeGVCFs calls this with useRaw=false, independently of the
    /// engine's useRawAnnotations flag. Per-key retention affects finalization,
    /// whereas keepCombined also controls VCF header descriptions.
    pub fn getVCFAnnotationDescriptions<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        useRaw: bool,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(16, |env|{
            let descriptions=env.new_object("java/util/LinkedHashSet","()V",&[])?;
            for a in &self.infoAnnotations{
                if !a.raw.is_empty() && (useRaw||self.keepRawCombinedAnnotations) {
                    // AS_QualByDepth uses its finalized header for both modes.
                    let keys=if a.name=="AS_QualByDepth"{a.keys}else{a.raw};
                    for key in keys {addLine(env,&descriptions,&mut self.registry,a,key)?;}
                }
                if !useRaw || a.raw.is_empty() {
                    // RMSMappingQuality.getKeyNames includes the raw key, but
                    // getDescriptions returns only the standard MQ line.
                    let keys=if a.name=="RMSMappingQuality"{&a.keys[..1]}else{a.keys};
                    for key in keys {addLine(env,&descriptions,&mut self.registry,a,key)?;}
                }
            }
            for a in self.genotypeAnnotations.iter().chain(&self.jumboInfoAnnotations).chain(&self.jumboGenotypeAnnotations){
                for key in a.keys {addLine(env,&descriptions,&mut self.registry,a,key)?;}
            }
            if self.dbSNP {
                let line=standardInfo(env,"DB")?;
                env.call_method(&descriptions,"add","(Ljava/lang/Object;)Z",&[(&line).into()])?;
            }
            if env.call_method(&descriptions,"contains","(Ljava/lang/Object;)Z",&[(&JObject::null()).into()])?.z()?{
                return Err(Failure(3,"java.lang.IllegalArgumentException: getVCFAnnotationDescriptions should not contain null. This error is likely due to an incorrect implementation of getDescriptions() in one or more of the annotation classes".to_owned()));
            }
            Ok(descriptions)
        })
    }
}

fn standardInfo<'j>(env: &mut JNIEnv<'j>, key: &str) -> HtsResult<JObject<'j>> {
    let id = env.new_string(key)?;
    Ok(env
        .call_static_method(
            "htsjdk/variant/vcf/VCFStandardHeaderLines",
            "getInfoLine",
            "(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFInfoHeaderLine;",
            &[(&id).into()],
        )?
        .l()?)
}

fn addLine(
    env: &mut JNIEnv,
    descriptions: &JObject,
    registry: &mut GATKVCFHeaderLines,
    a: &Annotation,
    key: &str,
) -> HtsResult<()> {
    env.with_local_frame(12, |env| {
        let line=match (a.name,key) {
            ("RMSMappingQuality","MQ")=>standardInfo(env,key)?,
            // AllelePseudoDepth defines both FORMAT lines itself.
            ("AllelePseudoDepth",_)=>{
                let id=env.new_string(key)?;
                let count=env.get_static_field("htsjdk/variant/vcf/VCFHeaderLineCount","R","Lhtsjdk/variant/vcf/VCFHeaderLineCount;")?.l()?;
                let ty=env.get_static_field("htsjdk/variant/vcf/VCFHeaderLineType","Float","Lhtsjdk/variant/vcf/VCFHeaderLineType;")?.l()?;
                let doc=env.new_string(if key=="DD"{"Allele depth based on Dirichlet posterior pseudo-counts"}else{"Allele Fraction based on Dirichlet posterior pseudo-counts"})?;
                env.new_object("htsjdk/variant/vcf/VCFFormatHeaderLine","(Ljava/lang/String;Lhtsjdk/variant/vcf/VCFHeaderLineCount;Lhtsjdk/variant/vcf/VCFHeaderLineType;Ljava/lang/String;)V",&[(&id).into(),(&count).into(),(&ty).into(),(&doc).into()])?
            }
            _=>match a.kind{
                Info|JumboInfo=>registry.getInfoLine(env,key,true)?,
                Format|JumboFormat=>registry.getFormatLine(env,key,true)?,
            }
        };
        env.call_method(descriptions,"add","(Ljava/lang/Object;)Z",&[(&line).into()])?;
        Ok(())
    })
}

fn putAll(env: &mut JNIEnv, target: &JObject, source: &JObject) -> HtsResult<()> {
    if !source.is_null() {
        env.call_method(target, "putAll", "(Ljava/util/Map;)V", &[source.into()])?;
    }
    Ok(())
}

impl VariantAnnotatorEngine {
    /// Invoke the annotation's own combineRawData routine for the first
    /// available key. Mutate the caller's map only after a successful call.
    pub fn combineAnnotations<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        allelesList: &JObject,
        annotationMap: &JObject,
        mut combineRawData: impl for<'e> FnMut(
            &mut JNIEnv<'e>,
            &'static str,
            &JObject,
            &JObject,
        ) -> HtsResult<JObject<'e>>,
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(8, |env| {
            let combined = env.new_object("java/util/HashMap", "()V", &[])?;
            for annotation in self.infoAnnotations.iter().filter(|a| !a.raw.is_empty()) {
                env.with_local_frame(20, |env| -> HtsResult<()> {
                    for &raw in annotation.raw {
                        let key = env.new_string(raw)?;
                        if env
                            .call_method(
                                annotationMap,
                                "containsKey",
                                "(Ljava/lang/Object;)Z",
                                &[(&key).into()],
                            )?
                            .z()?
                        {
                            let data = env
                                .call_method(
                                    annotationMap,
                                    "get",
                                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                                    &[(&key).into()],
                                )?
                                .l()?;
                            let values = combineRawData(env, annotation.name, allelesList, &data)?;
                            putAll(env, &combined, &values)?;
                            let keys = env
                                .call_method(annotationMap, "keySet", "()Ljava/util/Set;", &[])?
                                .l()?;
                            let remove = env.new_object("java/util/ArrayList", "()V", &[])?;
                            for &name in annotation.raw {
                                let id = env.new_string(name)?;
                                env.call_method(
                                    &remove,
                                    "add",
                                    "(Ljava/lang/Object;)Z",
                                    &[(&id).into()],
                                )?;
                            }
                            env.call_method(
                                &keys,
                                "removeAll",
                                "(Ljava/util/Collection;)Z",
                                &[(&remove).into()],
                            )?;
                        }
                    }
                    Ok(())
                })?;
            }
            Ok(combined)
        })
    }

    /// Preserve requested values across finalization. Every reducer sees the
    /// same pre-finalization context and its original, unsubset allele list.
    pub fn finalizeAnnotations<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        originalVC: &JObject,
        mut finalizeRawData: impl for<'e> FnMut(
            &mut JNIEnv<'e>,
            &'static str,
            &JObject,
            &JObject,
        ) -> HtsResult<JObject<'e>>,
    ) -> HtsResult<JObject<'j>> {
        use crate::gatk_vcf_constants::{
            AS_QUAL_KEY, RAW_GENOTYPE_COUNT_KEY, RAW_QUAL_APPROX_KEY, VARIANT_DEPTH_KEY,
        };
        env.with_local_frame_returning_local(24, |env| {
            let attrs = env
                .call_method(vc, "getAttributes", "()Ljava/util/Map;", &[])?
                .l()?;
            let variants = env.new_object(
                "java/util/LinkedHashMap",
                "(Ljava/util/Map;)V",
                &[(&attrs).into()],
            )?;
            let saved = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
            for &name in &self.rawAnnotationsToKeep {
                env.with_local_frame(6, |env| -> HtsResult<()> {
                    let key = env.new_string(name)?;
                    if env
                        .call_method(
                            &variants,
                            "containsKey",
                            "(Ljava/lang/Object;)Z",
                            &[(&key).into()],
                        )?
                        .z()?
                    {
                        let value = env
                            .call_method(
                                &variants,
                                "get",
                                "(Ljava/lang/Object;)Ljava/lang/Object;",
                                &[(&key).into()],
                            )?
                            .l()?;
                        env.call_method(
                            &saved,
                            "put",
                            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                            &[(&key).into(), (&value).into()],
                        )?;
                    }
                    Ok(())
                })?;
            }
            for annotation in self.infoAnnotations.iter().filter(|a| !a.raw.is_empty()) {
                env.with_local_frame(16, |env| -> HtsResult<()> {
                    let values = finalizeRawData(env, annotation.name, vc, originalVC)?;
                    putAll(env, &variants, &values)?;
                    if !self.keepRawCombinedAnnotations {
                        removeKeys(env, &variants, annotation.raw)?;
                    }
                    Ok(())
                })?;
            }
            if !self.keepRawCombinedAnnotations {
                removeKeys(
                    env,
                    &variants,
                    &[
                        AS_QUAL_KEY,
                        RAW_QUAL_APPROX_KEY,
                        VARIANT_DEPTH_KEY,
                        RAW_GENOTYPE_COUNT_KEY,
                    ],
                )?;
            }
            putAll(env, &variants, &saved)?;
            let builder = env.new_object(
                "htsjdk/variant/variantcontext/VariantContextBuilder",
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            env.call_method(
                &builder,
                "attributes",
                "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&variants).into()],
            )?;
            Ok(env
                .call_method(
                    &builder,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/VariantContext;",
                    &[],
                )?
                .l()?)
        })
    }
}

fn removeKeys(env: &mut JNIEnv, attributes: &JObject, keys: &[&str]) -> HtsResult<()> {
    for &key in keys {
        let id = env.new_string(key)?;
        env.call_method(
            attributes,
            "remove",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&id).into()],
        )?;
    }
    Ok(())
}

use crate::instance_method::invoke;
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine";

/// The calling tool owns the feature and reference contexts, likelihoods,
/// active plugin instances and its selection predicate for this variant.
pub trait AnnotationCalls<'j> {
    fn addAnnot(&mut self, env: &mut JNIEnv<'j>, name: &'static str) -> HtsResult<bool>;
    fn annotateGenotype(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        genotype: &JObject,
        builder: &JObject,
        jumbo: bool,
    ) -> HtsResult<()>;
    fn annotateInfo(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        mode: InfoMode,
    ) -> HtsResult<JObject<'j>>;
    /// Only WarnableAnnotationFailure is recoverable. A successful call
    /// returns a fresh local reference, even when the variant is unchanged.
    fn annotateRsID(&mut self, env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<Overlap<'j>>;
    fn annotateOverlaps(&mut self, env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<Overlap<'j>>;
}

pub enum Overlap<'j> {
    Annotated(JObject<'j>),
    WarnableAnnotationFailure(String),
}

#[derive(Clone, Copy)]
pub enum InfoMode {
    Standard,
    Raw,
    Jumbo { useFragmentHaplotypes: bool },
}

#[derive(Default, Clone, Copy)]
pub struct LikelihoodInputs {
    pub fragmentLikelihoods: bool,
    pub fragmentHaplotypeLikelihoods: bool,
    pub readHaplotypeAlleleLikelihoods: bool,
}

impl VariantAnnotatorEngine {
    pub fn annotateContext<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        self.annotateContextWithLikelihoods(env, vc, LikelihoodInputs::default(), ops)
    }

    pub fn annotateContextWithLikelihoods<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        inputs: LikelihoodInputs,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        if vc.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: vc cannot be null".to_owned(),
            ));
        }
        let builder = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[vc.into()],
        )?;
        let builder = env.auto_local(builder);
        let genotypes = self.annotateGenotypes(env, vc, inputs, ops)?;
        let genotypes = env.auto_local(genotypes);
        let updated=invoke!(env,&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&*genotypes).into()])?.l()?;
        let updated = env.auto_local(updated);
        let newVC = invoke!(
            env,
            &updated,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?;
        let newVC = env.auto_local(newVC);
        let attributes = self.addInfoAnnotations(env, vc, &newVC, inputs, ops)?;
        let attributes = env.auto_local(attributes);
        let updated = invoke!(
            env,
            &builder,
            "attributes",
            "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&*attributes).into()]
        )?
        .l()?;
        let updated = env.auto_local(updated);
        let annotated = invoke!(
            env,
            &updated,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?;
        if !self.dbSNP {
            // GenotypeGVCFs has no other comparison inputs.
            return Ok(annotated);
        }
        let annotated = env.auto_local(annotated);
        let result = match ops.annotateRsID(env, &annotated)? {
            Overlap::Annotated(rs) => ops.annotateOverlaps(env, &env.auto_local(rs))?,
            failed => failed,
        };
        match result {
            Overlap::Annotated(vc) => Ok(vc),
            Overlap::WarnableAnnotationFailure(message) => {
                let contig = crate::reference_types::text(env, &annotated, "getContig")?;
                let start = invoke!(env, &annotated, "getStart", "()I", &[])?.i()?;
                let end = invoke!(env, &annotated, "getEnd", "()I", &[])?.i()?;
                crate::logging_utils::log(env,OWNER,"warn",&format!("failed to apply variantOverlapAnnotator to VC at {contig}:{start}-{end}: {message}"))?;
                Ok(annotated.forget())
            }
        }
    }

    fn addInfoAnnotations<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        newVC: &JObject,
        inputs: LikelihoodInputs,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        let attrs = invoke!(env, newVC, "getAttributes", "()Ljava/util/Map;", &[])?.l()?;
        let attrs = env.auto_local(attrs);
        let info = env.new_object(
            "java/util/LinkedHashMap",
            "(Ljava/util/Map;)V",
            &[(&*attrs).into()],
        )?;
        let info = env.auto_local(info);
        // GenotypeGVCFs does not request expression transfers.
        for annotation in &self.infoAnnotations {
            if ops.addAnnot(env, annotation.name)? {
                let mode = if self.useRawAnnotations && !annotation.raw.is_empty() {
                    InfoMode::Raw
                } else {
                    InfoMode::Standard
                };
                let values = ops.annotateInfo(env, annotation.name, newVC, mode)?;
                putAll(env, &info, &env.auto_local(values))?;
            }
        }
        if (inputs.fragmentLikelihoods && inputs.fragmentHaplotypeLikelihoods)
            || inputs.readHaplotypeAlleleLikelihoods
        {
            // Jumbo INFO uses the original VC and bypasses addAnnot.
            for annotation in &self.jumboInfoAnnotations {
                let mode = InfoMode::Jumbo {
                    useFragmentHaplotypes: inputs.fragmentHaplotypeLikelihoods,
                };
                let values = ops.annotateInfo(env, annotation.name, vc, mode)?;
                let values = env.auto_local(values);
                invoke!(
                    env,
                    &info,
                    "putAll",
                    "(Ljava/util/Map;)V",
                    &[(&*values).into()]
                )?;
            }
        }
        Ok(info.forget())
    }

    fn annotateGenotypes<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        inputs: LikelihoodInputs,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        use std::sync::atomic::{AtomicBool, Ordering};
        static WARNED: AtomicBool = AtomicBool::new(false);
        let jumbo = inputs.fragmentLikelihoods && inputs.fragmentHaplotypeLikelihoods;
        if !self.jumboGenotypeAnnotations.is_empty()
            && !jumbo
            && !WARNED.swap(true, Ordering::Relaxed)
        {
            crate::logging_utils::log(env,OWNER,"warn","Jumbo genotype annotations requested but fragment likelihoods or haplotype likelihoods were not given.")?;
        }
        if self.genotypeAnnotations.is_empty() && self.jumboGenotypeAnnotations.is_empty() {
            return Ok(invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?);
        }
        let size = invoke!(env, vc, "getNSamples", "()I", &[])?.i()?;
        let out = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[size.into()],
            )?
            .l()?;
        let out = env.auto_local(out);
        let original = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let original = env.auto_local(original);
        let iter = invoke!(env, &original, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let iter = env.auto_local(iter);
        while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
            let gt = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let gt = env.auto_local(gt);
            let builder = env.new_object(
                "htsjdk/variant/variantcontext/GenotypeBuilder",
                "(Lhtsjdk/variant/variantcontext/Genotype;)V",
                &[(&*gt).into()],
            )?;
            let builder = env.auto_local(builder);
            for annotation in self
                .genotypeAnnotations
                .iter()
                .chain(self.jumboGenotypeAnnotations.iter().filter(|_| jumbo))
            {
                if ops.addAnnot(env, annotation.name)? {
                    ops.annotateGenotype(
                        env,
                        annotation.name,
                        vc,
                        &gt,
                        &builder,
                        matches!(annotation.kind, JumboFormat),
                    )?;
                }
            }
            let result = invoke!(
                env,
                &builder,
                "make",
                "()Lhtsjdk/variant/variantcontext/Genotype;",
                &[]
            )?
            .l()?;
            let result = env.auto_local(result);
            invoke!(
                env,
                &out,
                "add",
                "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                &[(&*result).into()]
            )?;
        }
        Ok(out.forget())
    }
}
