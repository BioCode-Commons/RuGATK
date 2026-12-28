//! Annotation construction, dispatch and VCF descriptions.
//! Its comparison feature inputs and requested expressions are empty.
#![allow(non_snake_case)]
use crate::java_stack_trace::{AtJavaSite, Site};
fn annotationSite(method: &'static str, line: i32) -> Site {
    Site::new("org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine",
        method, "VariantAnnotatorEngine.java", line)
}
use crate::{
    feature_manager::FeatureManager,
    simple_interval::SimpleInterval,
    variant_overlap_annotator::VariantOverlapAnnotator,
    gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    gatk_vcf_header_lines::GATKVCFHeaderLines,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::collections::BTreeSet;
use crate::{
    allele_specific_annotation_data::RawData, allele_subsetting_utils::MappingError,
    gatk_vcf_constants as keys, instance_method::invoke,
};
use jni::objects::JString;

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
        "DepthPerAlleleBySample" => (Format, &["AD"], &[]),
        "DepthPerSampleHC" => (Format, &["DP"], &[]),
        "ExcessHet" => (Info, &["ExcessHet"], &[]),
        "FisherStrand" => (Info, &["FS"], &[]),
        "FragmentDepthPerAlleleBySample" => (JumboFormat, &["FAD"], &[]),
        "FragmentLength" => (Info, &["MFRL"], &[]),
        "GenotypeSummaries" => (Info, &["NCC", "GQ_MEAN", "GQ_STDDEV"], &[]),
        "HaplotypeFilteringAnnotation" => (JumboInfo, &["ASSEMBLED_HAPS", "FILTERED_HAPS"], &[]),
        "InbreedingCoeff" => (Info, &["InbreedingCoeff"], &[]),
        "IndelClassify" => (Info, &["X_IC"], &[]),
        "IndelLength" => (Info, &["X_IL"], &[]),
        "LikelihoodRankSumTest" => (Info, &["LikelihoodRankSum"], &[]),
        "MappingQuality" => (Info, &["MMQ"], &[]),
        "MappingQualityRankSumTest" => (Info, &["MQRankSum"], &[]),
        "MappingQualityZero" => (Info, &["MQ0"], &[]),
        "OrientationBiasReadCounts" => (JumboFormat, &["F1R2", "F2R1"], &[]),
        "OriginalAlignment" => (Info, crate::original_alignment::getKeyNames(), &[]),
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
        _ => {
            let names = crate::flow_annotator_base::getKeyNames(name)
                .ok_or_else(|| Failure(3, format!("Unexpected annotation type: {name}")))?;
            (Info, names, &[])
        }
    };
    Ok(Annotation {
        name,
        kind,
        keys,
        raw,
    })
}

type VariantInput = (String, Option<String>);

enum OverlapSource {
    Disabled,
    External,
    Indexed(VariantOverlapAnnotator<VariantInput>),
}

pub struct VariantAnnotatorEngine {
    homRefAnnotationsEmptyWithoutReads: bool,
    infoAnnotations: Vec<Annotation>,
    genotypeAnnotations: Vec<Annotation>,
    jumboInfoAnnotations: Vec<Annotation>,
    jumboGenotypeAnnotations: Vec<Annotation>,
    variantOverlapAnnotator: OverlapSource,
    pub(crate) flowAnnotations: crate::flow_annotator_base::FlowAnnotations,
    pub(crate) noReadLikelihoods: bool,
    // A supplied PED needs lazy resolution by the calling annotation instance.
    founderIds: Option<Vec<String>>,
    warnedNoTrios: std::sync::atomic::AtomicBool,
    pub(crate) originalAlignment: crate::original_alignment::OriginalAlignment,
    allowOlderRawKeyValues: bool,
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
            flowAnnotations: crate::flow_annotator_base::FlowAnnotations::new(plugin.flow.flowOrder(), plugin.getResolvedInstances()),
            noReadLikelihoods: false,
            homRefAnnotationsEmptyWithoutReads: false,
            warnedNoTrios: std::sync::atomic::AtomicBool::new(false),
            originalAlignment: Default::default(),
            allowOlderRawKeyValues: plugin.annotationArguments.allowOlderRawKeyValues,
            founderIds: plugin.pedigree.getPedigreeFile().is_none()
                .then(|| plugin.pedigree.founderIds().to_vec()),
            variantOverlapAnnotator: if dbSNP {
                OverlapSource::External
            } else {
                OverlapSource::Disabled
            },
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
        // The plugin lists are fixed for the entire traversal.
        engine.homRefAnnotationsEmptyWithoutReads = engine.homRefAnnotationsAreEmpty();
        Ok(engine)
    }
    /// GenotypeGVCFs has an empty list of comparison inputs. Its only
    /// optional overlap is the dbSNP track, which supplies both IDs and DB.
    pub(crate) fn initializeOverlapAnnotator(&mut self, path: &str, tag: Option<&str>) {
        let db = (path.to_owned(), tag.map(str::to_owned));
        self.variantOverlapAnnotator = OverlapSource::Indexed(VariantOverlapAnnotator {
            dbSNP: Some(db.clone()),
            overlaps: vec![(db, "DB".to_owned())],
        });
    }

    pub(crate) fn infoKeysForReblocking(&self) -> impl Iterator<Item = (&'static str, &'static [&'static str], &'static [&'static str])> + '_ {
        self.infoAnnotations.iter().chain(&self.jumboInfoAnnotations).map(|a| (a.name, a.keys, a.raw))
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
    pub(crate) fn requestedReducibleKeys(&self) -> &[&'static str] {
        &self.reducibleKeys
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
            if !matches!(self.variantOverlapAnnotator, OverlapSource::Disabled) {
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
                    let values = match (self.noReadLikelihoods, annotation.name) {
                        (true, "RawGtCount") => JObject::null(),
                        (true, "AS_MappingQualityRankSumTest" | "AS_BaseQualityRankSumTest" | "AS_ReadPosRankSumTest") => {
                            crate::as_rank_sum_test::finalizeRawData(env, vc, originalVC, annotation.raw[0], annotation.keys[0])?
                        }
                        (true, "AS_FisherStrand") => crate::as_strand_bias_test::finalizeRawData(env, vc, originalVC, crate::strand_bias_test::StrandBiasTest::FisherStrand)?,
                        (true, "AS_StrandOddsRatio") => crate::as_strand_bias_test::finalizeRawData(env, vc, originalVC, crate::strand_bias_test::StrandBiasTest::StrandOddsRatio)?,
                        (true, "AS_QualByDepth") => crate::as_qual_by_depth::finalizeRawData(env, vc, originalVC)?,
                        (true, "RMSMappingQuality") => crate::rms_mapping_quality::finalizeRawData(env, vc, self.allowOlderRawKeyValues)?,
                        (true, "AS_RMSMappingQuality") => crate::as_rms_mapping_quality::finalizeRawData(env, vc, originalVC)?,
                        _ => finalizeRawData(env, annotation.name, vc, originalVC)?,
                    };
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
    fn annotateRsID(&mut self, _env: &mut JNIEnv<'j>, _vc: &JObject) -> HtsResult<Overlap<'j>> {
        Err(missingFeatureContext())
    }
    fn annotateOverlaps(&mut self, _env: &mut JNIEnv<'j>, _vc: &JObject) -> HtsResult<Overlap<'j>> {
        Err(missingFeatureContext())
    }
}

fn missingFeatureContext() -> Failure {
    Failure(3, "dbSNP annotation requires a feature context".to_owned())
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

/// Immutable read evidence for the current variant. The row indices use VC
/// allele order; strand access uses sample and evidence order in the matrices.
pub struct ReadLikelihoods<'a> {
    pub variant: &'a crate::per_allele_annotation::Variant<'a>,
    pub likelihoods: &'a crate::per_allele_annotation::Likelihoods<'a>,
    pub isReverse: &'a dyn Fn(usize, usize) -> bool,
    pub rankSum: &'a crate::mann_whitney_u::MannWhitneyU,
}

impl ReadLikelihoods<'_> {
    fn addRawInfo(
        &self,
        env: &mut JNIEnv,
        annotation: &Annotation,
        vc: &JObject,
        info: &JObject,
    ) -> HtsResult<bool> {
        use crate::rank_sum_test::RankSumTest;
        let rank = match annotation.name {
            "AS_BaseQualityRankSumTest" => Some(RankSumTest::BaseQuality),
            "AS_MappingQualityRankSumTest" => Some(RankSumTest::MappingQuality),
            "AS_ReadPosRankSumTest" => Some(RankSumTest::ReadPosition),
            "AS_RMSMappingQuality" => None,
            "AS_FisherStrand" | "AS_StrandOddsRatio" => {
                let values = crate::as_strand_bias_test::annotateRawDataWithLikelihoods(env, vc, self)?;
                putAll(env, info, &values)?;
                return Ok(true);
            }
            _ => return Ok(false),
        };
        let value = match rank {
            Some(test) => crate::as_rank_sum_test::annotateRawDataWithLikelihoods(env, vc, self, test)?,
            None => crate::as_rms_mapping_quality::annotateRawDataWithLikelihoods(env, self)?,
        };
        let encoded = env.new_string(value)?;
        crate::annotation_values::put(env, info, annotation.raw[0], &encoded)?;
        Ok(true)
    }

    /// Standard read INFO annotations. Leave other annotations to the caller.
    fn addInfo(
        &self,
        env: &mut JNIEnv,
        name: &str,
        vc: &JObject,
        info: &JObject,
    ) -> HtsResult<bool> {
        use crate::annotation_values::put;
        use crate::per_allele_annotation::PerAlleleAnnotation;
        use crate::rank_sum_test::RankSumTest;
        let rank = match name {
            "BaseQualityRankSumTest" => Some(RankSumTest::BaseQuality),
            "MappingQualityRankSumTest" => Some(RankSumTest::MappingQuality),
            "ReadPosRankSumTest" => Some(RankSumTest::ReadPosition),
            "ClippingRankSumTest" => Some(RankSumTest::Clipping),
            "LikelihoodRankSumTest" => Some(RankSumTest::Likelihood),
            _ => None,
        };
        if let Some(test) = rank {
            let values = test.annotateWithLikelihoods(
                env, vc, Some((self.variant, self.likelihoods)), self.rankSum,
            )?;
            putAll(env, info, &values)?;
            return Ok(true);
        }

        let annotation: &dyn PerAlleleAnnotation = match name {
            "BaseQuality" => &crate::base_quality::BaseQuality,
            "MappingQuality" => &crate::mapping_quality::MappingQuality,
            "ReadPosition" => &crate::read_position::ReadPosition,
            "FragmentLength" => &crate::fragment_length::FragmentLength,
            "Coverage" => {
                let matrices: Vec<_> = self.likelihoods.samples.iter().map(|s| s.likelihoods).collect();
                let values = crate::coverage::annotateWithLikelihoods(env, vc, Some(&matrices))?;
                putAll(env, info, &values)?;
                return Ok(true);
            }
            "AS_StrandBiasMutectAnnotation" => {
                if let Some((key, counts)) = crate::as_strand_bias_mutect_annotation::annotate(
                    env, self.variant, Some(self.likelihoods), self.isReverse,
                )? {
                    let value = env.new_string(counts)?;
                    put(env, info, key, &value)?;
                }
                return Ok(true);
            }
            "BaseQualityHistogram" => {
                if let Some((key, bins)) = crate::base_quality_histogram::annotate(
                    env, self.variant, Some(self.likelihoods),
                )? {
                    // BaseQualityHistogram returns an ArrayList<Integer>, unlike
                    // the primitive arrays emitted by PerAlleleAnnotation.
                    let list = env.new_object("java/util/ArrayList", "(I)V", &[(bins.len() as i32).into()])?;
                    for count in bins {
                        let value = env.call_static_method(
                            "java/lang/Integer", "valueOf", "(I)Ljava/lang/Integer;", &[count.into()],
                        )?.l()?;
                        let value = env.auto_local(value);
                        invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[(&*value).into()])?.z()?;
                    }
                    put(env, info, key, &list)?;
                }
                return Ok(true);
            }
            _ => return Ok(false),
        };
        if let Some((key, values)) = annotation.annotate(env, self.variant, Some(self.likelihoods))? {
            let array = env.new_int_array(values.len() as i32)?;
            env.set_int_array_region(&array, 0, &values)?;
            put(env, info, key, &array)?;
        }
        Ok(true)
    }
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
        self.annotateContextImpl(env, vc, inputs, None, None, ops)
    }

    pub fn annotateContextWithReadLikelihoods<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        inputs: LikelihoodInputs,
        reads: &ReadLikelihoods,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        self.annotateContextImpl(env, vc, inputs, Some(reads), None, ops)
    }

    /// GenotypeGVCFs has just materialized all genotypes and cleaned FORMAT.
    /// Its HomRef selection admits only rank-sum and mapping-quality INFO
    /// annotations, which return empty maps without read likelihoods. Keep
    /// all overlap lookups, jumbo annotation warnings and custom selections.
    pub(crate) fn canReuseCleanHomRef(&self) -> bool {
        self.noReadLikelihoods
            && !self.useRawAnnotations
            && matches!(self.variantOverlapAnnotator, OverlapSource::Disabled)
            && self.homRefAnnotationsEmptyWithoutReads
    }

    fn homRefAnnotationsAreEmpty(&self) -> bool {
        use crate::genotype_gvcfs_engine::AnnotationSelection::HomRef;
        self.jumboGenotypeAnnotations.is_empty()
            && self.jumboInfoAnnotations.is_empty()
            && !self.genotypeAnnotations.iter().any(|a| HomRef.addAnnot(a.name))
            && self.infoAnnotations.iter().all(|a| {
                !HomRef.addAnnot(a.name) || matches!(a.name,
                    "BaseQualityRankSumTest" | "ClippingRankSumTest" | "LikelihoodRankSumTest"
                    | "MappingQualityRankSumTest" | "ReadPosRankSumTest" | "AS_BaseQualityRankSumTest"
                    | "AS_MappingQualityRankSumTest" | "AS_ReadPosRankSumTest"
                    | "RMSMappingQuality" | "AS_RMSMappingQuality")
            })
    }

    /// The traversal interval belongs to the current locus, not the
    /// re-genotyped (and potentially trimmed) VariantContext.
    pub fn annotateContextWithFeatures<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        manager: &mut FeatureManager,
        interval: Option<&SimpleInterval>,
        ops: &mut impl AnnotationCalls<'j>,
    ) -> HtsResult<JObject<'j>> {
        self.annotateContextImpl(
            env, vc, LikelihoodInputs::default(), None, Some((manager, interval)), ops,
        ).at_pending(env, annotationSite("annotateContext", 338))
    }

    fn annotateContextImpl<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        inputs: LikelihoodInputs,
        reads: Option<&ReadLikelihoods>,
        features: Option<(&mut FeatureManager, Option<&SimpleInterval>)>,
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
        let attributes = self.addInfoAnnotations(env, vc, &newVC, inputs, reads, ops)
            .at_pending(env, annotationSite("annotateContext", 367))?;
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
        let annotated = env.auto_local(annotated);
        let result = match &self.variantOverlapAnnotator {
            OverlapSource::Disabled => return Ok(annotated.forget()),
            OverlapSource::Indexed(overlap) => {
                let (manager, interval) = features.ok_or_else(missingFeatureContext)?;
                let mut lookup = |env: &mut JNIEnv<'j>, input: &VariantInput, start| {
                    manager.getValuesAtStart(env, Some(&input.0), input.1.as_deref(), interval, start)
                };
                // Preserve the two independent queries and their cache updates.
                let rs = overlap.annotateRsID(env, &annotated, &mut lookup)?;
                let rs = env.auto_local(rs);
                Overlap::Annotated(overlap.annotateOverlaps(env, &rs, lookup)?)
            }
            OverlapSource::External => match ops.annotateRsID(env, &annotated)? {
                Overlap::Annotated(rs) => ops.annotateOverlaps(env, &env.auto_local(rs))?,
                failed => failed,
            },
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
        reads: Option<&ReadLikelihoods>,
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
                if let (false, InfoMode::Raw, Some(evidence)) = (self.noReadLikelihoods, mode, reads) {
                    let handled = env.with_local_frame(16, |env| {
                        evidence.addRawInfo(env, annotation, newVC, &info)
                    }).at_pending(env, annotationSite("addInfoAnnotations", 392))?;
                    if handled {
                        continue;
                    }
                }
                if let (false, InfoMode::Standard, Some(evidence)) = (self.noReadLikelihoods, mode, reads) {
                    let handled = env.with_local_frame(16, |env| {
                        evidence.addInfo(env, annotation.name, newVC, &info)
                    }).at_pending(env, annotationSite("addInfoAnnotations", 394))?;
                    if handled {
                        continue;
                    }
                }
                let values = match (self.noReadLikelihoods, mode, annotation.name, &self.founderIds) {
                    (true, InfoMode::Standard, "UniqueAltReadCount", _) => {
                        crate::unique_alt_read_count::annotateWithoutLikelihoods(env, newVC)
                            .at_pending(env, annotationSite("addInfoAnnotations", 394))?
                    }
                    (true, InfoMode::Standard, "OriginalAlignment", _) => {
                        self.originalAlignment.annotate(env, newVC, None, None)
                            .at_pending(env, annotationSite("addInfoAnnotations", 394))?
                    }
                    // PedigreeAnnotation.getTrios() returns an empty set without a PED,
                    // including when the caller supplied founder IDs only.
                    (true, InfoMode::Standard, "PossibleDeNovo" | "TransmittedSingleton", Some(_)) => {
                        crate::utils::nonNull(newVC)?;
                        if annotation.name == "TransmittedSingleton" {
                            if !self.warnedNoTrios.swap(true, std::sync::atomic::Ordering::Relaxed) {
                                crate::logging_utils::log(env,
                                    "org.broadinstitute.hellbender.tools.walkers.annotator.TransmittedSingleton",
                                    "warn", "Submitted pedigree has no trios. TransmittedSingleton annotation will not be calculated.")?;
                            }
                            invoke!(env, newVC, "isBiallelic", "()Z", &[])?.z()?;
                        }
                        crate::annotation_values::empty_map(env)?
                    }
                    (true, InfoMode::Standard, "IndelClassify" | "IndelLength", _) => {
                        crate::flow_annotator_base::annotateIndel(env, newVC, annotation.name == "IndelLength")?
                    }
                    // GenotypeSummaries uses the updated genotypes, independent of read likelihoods.
                    (_, InfoMode::Standard, "GenotypeSummaries", _)
                        if self.noReadLikelihoods || reads.is_some() => {
                        env.with_local_frame_returning_local(24, |env| crate::genotype_summaries::annotate(env, newVC))?
                    }
                    (true, InfoMode::Standard, "SampleList", _) => {
                        env.with_local_frame_returning_local(16, |env| crate::annotation_sample_list::annotate(env, newVC))?
                    }
                    // RawGtCount only implements combination. All three other hooks return null.
                    (true, _, "RawGtCount", _) => JObject::null(),
                    (true, InfoMode::Standard, "CountNs", _) => {
                        crate::count_ns::annotate(env, newVC, None)?
                    }
                    (true, InfoMode::Standard, "BaseQuality" | "MappingQuality" | "FragmentLength" |
                        "ReadPosition" | "BaseQualityHistogram", _) => {
                        // PerAlleleAnnotation and BaseQualityHistogram reject a
                        // null variant before checking the absence of read likelihoods.
                        crate::utils::nonNull(newVC)?;
                        crate::annotation_values::empty_map(env)?
                    }
                    (_, InfoMode::Standard, "MappingQualityZero", _)
                        if self.noReadLikelihoods || reads.is_some() => {
                        let likelihoods = if self.noReadLikelihoods { None } else { reads.map(|r| r.likelihoods) };
                        crate::mapping_quality_zero::annotateWithLikelihoods(env, newVC, likelihoods)?
                    }
                    (true, InfoMode::Standard, "AS_StrandBiasMutectAnnotation", _) => {
                        crate::utils::nonNull(newVC)?;
                        // GATK uses StrandBiasBySample's logger for every missing likelihood map.
                        crate::logging_utils::log(env,
                            "org.broadinstitute.hellbender.tools.walkers.annotator.StrandBiasBySample",
                            "warn", "Annotation will not be calculated, alleleLikelihoodMap is null")?;
                        JObject::null()
                    }
                    (true, InfoMode::Standard, "BaseQualityRankSumTest" | "MappingQualityRankSumTest" | "ReadPosRankSumTest" |
                        "ClippingRankSumTest" | "LikelihoodRankSumTest" | "AS_MappingQualityRankSumTest" | "AS_BaseQualityRankSumTest" | "AS_ReadPosRankSumTest", _) => {
                        crate::rank_sum_test::annotate(env, newVC)?
                    }
                    (true, InfoMode::Raw, "AS_MappingQualityRankSumTest" | "AS_BaseQualityRankSumTest" | "AS_ReadPosRankSumTest", _) => {
                        crate::as_rank_sum_test::annotateRawData(env)?
                    }
                    (true, InfoMode::Standard, "AS_FisherStrand" | "AS_StrandOddsRatio", _) => crate::as_strand_bias_test::annotate(env, newVC)?,
                    (true, InfoMode::Raw, "AS_FisherStrand" | "AS_StrandOddsRatio", _) => crate::as_strand_bias_test::annotateRawData(env)?,
                    (true, InfoMode::Standard, "FisherStrand", _) => crate::strand_bias_test::StrandBiasTest::FisherStrand.annotate(env, newVC)?,
                    (true, InfoMode::Standard, "StrandOddsRatio", _) => crate::strand_bias_test::StrandBiasTest::StrandOddsRatio.annotate(env, newVC)?,
                    (false, _, "RMSMappingQuality", _) if reads.is_some() => {
                        let likelihoods = reads.map(|r| r.likelihoods);
                        if matches!(mode, InfoMode::Raw) {
                            crate::rms_mapping_quality::annotateRawDataWithLikelihoods(env, newVC, likelihoods)
                                .at_pending(env, annotationSite("addInfoAnnotations", 392))?
                        } else {
                            crate::rms_mapping_quality::annotateWithLikelihoods(env, newVC, likelihoods)
                                .at_pending(env, annotationSite("addInfoAnnotations", 394))?
                        }
                    }
                    (true, InfoMode::Standard, "RMSMappingQuality", _) => crate::rms_mapping_quality::annotate(env, newVC)?,
                    (true, InfoMode::Raw, "RMSMappingQuality", _) => crate::rms_mapping_quality::annotateRawData(env, newVC)?,
                    (true, _, "AS_RMSMappingQuality", _) => crate::as_rms_mapping_quality::annotate(env, newVC)?,
                    (true, InfoMode::Standard, "AS_QualByDepth", _) => {
                        crate::as_qual_by_depth::annotate(env, newVC)?
                    }
                    (_, InfoMode::Raw, "AS_QualByDepth", _) if self.noReadLikelihoods || reads.is_some() => {
                        crate::as_qual_by_depth::annotateRawData(env)?
                    }
                    (true, InfoMode::Standard, "QualByDepth", _) => {
                        crate::qual_by_depth::germline::annotate(env, newVC)?
                    }
                    (true, InfoMode::Standard, "Coverage", _) => crate::coverage::annotateWithoutLikelihoods(env, newVC)?,
                    (_, InfoMode::Standard, "AS_InbreedingCoeff", _) if self.noReadLikelihoods || reads.is_some() => {
                        crate::as_inbreeding_coeff::germline::annotate(env, newVC)?
                    }
                    (true, InfoMode::Standard, "ChromosomeCounts", _) => {
                        env.with_local_frame_returning_local(12, |env| crate::chromosome_counts::annotate(env, newVC))?
                    }
                    (_, InfoMode::Standard, "ExcessHet" | "InbreedingCoeff", Some(ids))
                        if self.noReadLikelihoods || reads.is_some() => {
                        env.with_local_frame_returning_local(24, |env| {
                            let founders = crate::pedigree_annotation::PedigreeAnnotation::selectFounderGenotypes(env, newVC, ids)?;
                            if annotation.name == "ExcessHet" {
                                crate::excess_het::germline::annotate(env, newVC, &founders)
                            } else {
                                crate::inbreeding_coeff::germline::annotate(env, newVC, &founders)
                            }
                        })?
                    }
                    _ => ops.annotateInfo(env, annotation.name, newVC, mode)?,
                };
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
                    if self.noReadLikelihoods {
                        match annotation.name {
                            "DepthPerAlleleBySample" => {
                                crate::depth_per_allele_by_sample::annotateWithoutLikelihoods(
                                    env, vc, &gt, &builder,
                                )?;
                                continue;
                            }
                            "AlleleFraction" => {
                                crate::allele_fraction::annotateWithoutLikelihoods(
                                    env, vc, &gt, &builder,
                                )?;
                                continue;
                            }
                            "DepthPerSampleHC" => {
                                crate::depth_per_sample_hc::annotateWithoutLikelihoods(
                                    env, vc, &gt, &builder,
                                )?;
                                continue;
                            }
                            "StrandBiasBySample" => {
                                crate::strand_bias_by_sample::annotateWithoutLikelihoods(
                                    env, vc, &gt, &builder,
                                )?;
                                continue;
                            }
                            // This annotation returns before inspecting any
                            // of its other arguments when likelihoods are null.
                            "AllelePseudoDepth" => continue,
                            _ => {}
                        }
                    }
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

// Requested reducible annotations in reference-confidence merges.
pub(crate) struct Bucket<'j> {
    pub(crate) key: String,
    pub(crate) values: JObject<'j>,
    pub(crate) raw: bool,
    pub(crate) remapped: Vec<JObject<'j>>,
}

/// Reducible keys are in the active annotation engine's insertion order. A key
/// consumed here must not subsequently enter the numeric-median branch.
pub(crate) fn combineAnnotations(
    env: &mut JNIEnv,
    targets: &JObject,
    requested: &JObject,
    buckets: &[Bucket],
    attributes: &JObject,
) -> Result<(), MappingError> {
    if !buckets.iter().any(|b| b.raw) {
        return Ok(());
    }
    let it = invoke!(env, requested, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let mut combined_as_qd = false;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let key = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let key = env.auto_local(JString::from(key));
        let name: String = env.get_string(&key)?.into();
        let Some(bucket) = buckets.iter().find(|b| b.raw && b.key == name) else {
            continue;
        };
        // AS_QD consumes all its raw keys after combining the first one
        // present in getRawKeyNames order. Always return the primary key.
        let as_qd = matches!(name.as_str(),
            keys::AS_RAW_QUAL_APPROX_KEY | keys::AS_QUAL_KEY | keys::AS_VARIANT_DEPTH_KEY);
        if as_qd && combined_as_qd {
            continue;
        }
        combined_as_qd |= as_qd;
        env.with_local_frame(24,|env|->Result<(),MappingError>{
            let result=if name==keys::RAW_MAPPING_QUALITY_WITH_DEPTH_KEY{
                crate::rms_mapping_quality::combineRawData(env,&bucket.values)?
            }else if name==keys::RAW_GENOTYPE_COUNT_KEY{
                crate::raw_gt_count::combine_raw_strings(env,&bucket.values)?
            }else{
                let data=RawData::new(env,targets,&bucket.remapped,&bucket.values)?;
                let value=match name.as_str(){
                    _ if as_qd => crate::as_qual_by_depth::combineRawData(env,&data)?,
                    keys::AS_RAW_RMS_MAPPING_QUALITY_KEY=>crate::as_rms_mapping_quality::combineRawData(env,&data)?,
                    keys::AS_SB_TABLE_KEY=>crate::as_strand_bias_test::combineRawData(env,&data)?,
                    keys::AS_RAW_BASE_QUAL_RANK_SUM_KEY|keys::AS_RAW_MAP_QUAL_RANK_SUM_KEY|keys::AS_RAW_READ_POS_RANK_SUM_KEY=>crate::as_rank_sum_test::combineRawData(env,&data)?,
                    _=>return Err(MappingError::Java(format!("java.lang.UnsupportedOperationException: Unsupported reducible annotation {name}"))),
                };
                env.new_string(value)?.into()
            };
            let primary;
            let key = if as_qd && name != keys::AS_RAW_QUAL_APPROX_KEY {
                primary = env.new_string(keys::AS_RAW_QUAL_APPROX_KEY)?;
                &primary
            } else {
                &*key
            };
            invoke!(env,attributes,"put","(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",&[key.into(),(&result).into()])?;
            Ok(())
        })?;
    }
    Ok(())
}
