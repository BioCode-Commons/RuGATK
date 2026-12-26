//! Read orientation bias for SNPs and MNPs, using the sample-specific learned priors.
#![allow(non_snake_case)]
use crate::{
    artifact_prior_collection_native::ArtifactPriorCollection,
    artifact_state::ArtifactState,
    f1r2_filter_constants::{MIDDLE_INDEX, REFERENCE_CONTEXT_SIZE, REF_CONTEXT_PADDING},
    failure::HtsResult,
    gatk_vcf_constants as keys,
    learn_read_orientation_model_engine_native::LearnReadOrientationModelEngine,
    mutect2_filter::{weightedMedianPosteriorProbability, Mutect2Filter},
    mutect2_filtering_engine_native::Mutect2FilteringEngine,
    mutect2_variant_filter::{self, Mutect2VariantFilter},
    mutect_error_type::ErrorType,
    nucleotide::Nucleotide,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    somatic_clustering_model::ln,
    variant_context_getters_native::attributeValueToDoubleArray,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Genotype, VariantAttribute as Value, VariantContext,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr, math::max_f64};
use std::{cell::RefCell, collections::HashMap, path::PathBuf};

pub struct ReadOrientationFilter<'a> {
    engine: &'a Mutect2FilteringEngine,
    reference: RefCell<&'a mut ReferenceContext>,
    model: RefCell<LearnReadOrientationModelEngine>,
    artifactPriorCollections: HashMap<Option<String>, ArtifactPriorCollection>,
}

fn index(values: &[i32], i: usize) -> HtsResult<i32> {
    values.get(i).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", values.len()),
        )
    })
}
fn getAttributeAsIntArray(g: &Genotype, key: &str) -> HtsResult<Option<Vec<i32>>> {
    g.withExtendedAttribute(key, |value| {
        let text = match value {
            None | Some(Value::Null) => return Ok(None),
            Some(Value::Integers(values)) => return Ok(Some(values.clone())),
            Some(v) => v.to_string(),
        };
        let text = text.trim_matches(|c| c <= ' ').replace(['[', ']'], "");
        let fields = text.trim_end_matches(',');
        if fields.is_empty() && !text.is_empty() {
            return Ok(Some(Vec::new()));
        }
        fields
            .split(',')
            .map(|v| {
                let v = v.trim_matches(|c| c <= ' ');
                if v == "." {
                    return Ok(0);
                }
                parseInt(&JStr::from(v)).map_err(|_| {
                    exception(
                        "org.broadinstitute.hellbender.exceptions.GATKException",
                        format!("INFO annotation '{key}' contains a non-int value '{v}'"),
                    )
                })
            })
            .collect::<HtsResult<Vec<_>>>()
            .map(Some)
    })
}
impl<'a> ReadOrientationFilter<'a> {
    pub fn new(
        engine: &'a Mutect2FilteringEngine,
        reference: &'a mut ReferenceContext,
        readOrientationPriorTables: &[PathBuf],
    ) -> HtsResult<Self> {
        let mut artifactPriorCollections = HashMap::new();
        for file in readOrientationPriorTables {
            let collection = ArtifactPriorCollection::readArtifactPriors(file)?;
            artifactPriorCollections.insert(collection.getSample().map(str::to_owned), collection);
        }
        // This filter uses single-site responsibilities, never EM or depth capping.
        let model = LearnReadOrientationModelEngine::new(0, 0, 0., ln)?;
        Ok(Self {
            engine,
            reference: RefCell::new(reference),
            model: RefCell::new(model),
            artifactPriorCollections,
        })
    }
    pub fn getF1R2(g: &Genotype) -> HtsResult<Option<Vec<i32>>> {
        getAttributeAsIntArray(g, keys::F1R2_KEY)
    }
    pub fn getF2R1(g: &Genotype) -> HtsResult<Option<Vec<i32>>> {
        getAttributeAsIntArray(g, keys::F2R1_KEY)
    }

    pub fn artifactProbability(&self, vc: &VariantContext, g: &Genotype) -> HtsResult<f64> {
        if g.isHomRef() || !(vc.isSNP() || vc.isMNP()) {
            return Ok(0.);
        }
        let Some(priors) = self
            .artifactPriorCollections
            .get(&g.getSampleName().map(str::to_owned))
        else {
            return Ok(0.);
        };
        let key = keys::TUMOR_LOG_10_ODDS_KEY;
        let lods =
            attributeValueToDoubleArray(vc.getAttribute(key), key, -1.)?.ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Null object is not allowed here.",
                )
            })?;
        if lods.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "array may not be empty",
            ));
        }
        let mut indexOfMaxTumorLod = 0;
        for i in 1..lods.len() {
            if lods[i] > lods[indexOfMaxTumorLod] {
                indexOfMaxTumorLod = i;
            }
        }
        let alt = vc
            .getAlternateAlleles()
            .get(indexOfMaxTumorLod)
            .ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!(
                        "Index {} out of bounds for length {}",
                        indexOfMaxTumorLod + 1,
                        vc.getAlleles().len()
                    ),
                )
            })?;
        let mut max = 0.;
        let mut counts = None;
        for (offset, &byte) in alt.getBases().iter().enumerate() {
            let base = Nucleotide::decode(byte);
            if base.encodeAsByte() != byte {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "No enum constant org.broadinstitute.hellbender.utils.Nucleotide.{}",
                        byte as char
                    ),
                ));
            }
            let pos = vc.getStart().wrapping_add(offset as i32);
            let p = self.artifactProbabilityAt(
                priors,
                vc,
                pos,
                g,
                indexOfMaxTumorLod,
                base,
                &mut counts,
            )?;
            max = max_f64(max, p);
        }
        Ok(max)
    }

    fn artifactProbabilityAt(
        &self,
        priors: &ArtifactPriorCollection,
        vc: &VariantContext,
        pos: i32,
        g: &Genotype,
        indexOfMaxTumorLod: usize,
        altBase: Nucleotide,
        counts: &mut Option<(i32, i32, i32)>,
    ) -> HtsResult<f64> {
        if pos < 1 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "start position must be positive",
            ));
        }
        if pos > vc.getEnd() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "position must be smaller than end position",
            ));
        }
        let mut reference = self.reference.borrow_mut();
        let contig = vc.getContig();
        let len = reference
            .getSequenceDictionary()?
            .getSequence(contig)
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    format!("Contig {contig} not in reference dictionary"),
                )
            })?
            .getSequenceLength();
        if pos <= REF_CONTEXT_PADDING || pos > len - REF_CONTEXT_PADDING {
            return Ok(0.);
        }
        let kmer =
            reference.getBases(contig, pos - REF_CONTEXT_PADDING, pos + REF_CONTEXT_PADDING)?;
        if kmer.contains(&b'N') {
            return Ok(0.);
        }
        if kmer.len() != REFERENCE_CONTEXT_SIZE {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!(
                    "kmer must have length {REFERENCE_CONTEXT_SIZE} but got {}",
                    kmer.len()
                ),
            ));
        }
        let refAllele = Nucleotide::decode(kmer[MIDDLE_INDEX]);
        // MNPs have the same counts for all bases. Delay their conversion until
        // the first usable context so missing or clipped reference still wins.
        let (depth, altCount, altF1R2) = if let Some(c) = *counts {
            c
        } else {
            if !(g.hasExtendedAttribute(keys::F1R2_KEY) && g.hasExtendedAttribute(keys::F2R1_KEY)) {
                return Ok(0.);
            }
            let f1r2 = Self::getF1R2(g)?.unwrap_or_default();
            let f2r1 = Self::getF2R1(g)?.unwrap_or_default();
            let refCount = index(&f1r2, 0)?.wrapping_add(index(&f2r1, 0)?);
            let altF1R2 = index(&f1r2, indexOfMaxTumorLod + 1)?;
            let altCount = altF1R2.wrapping_add(index(&f2r1, indexOfMaxTumorLod + 1)?);
            let c = (refCount.wrapping_add(altCount), altCount, altF1R2);
            *counts = Some(c);
            c
        };
        let Some(prior) = priors.get(std::str::from_utf8(&kmer).map_err(internal)?) else {
            return Ok(0.);
        };
        let posterior = self.model.borrow_mut().computeResponsibilitiesForVariant(
            refAllele,
            altBase,
            altCount,
            altF1R2,
            depth,
            prior.getPi(),
        )?;
        let a = ArtifactState::getF1R2StateForAlt(altBase)?.ordinal();
        let b = ArtifactState::getF2R1StateForAlt(altBase)?.ordinal();
        Ok(max_f64(posterior[a], posterior[b]))
    }
}
impl Mutect2VariantFilter for ReadOrientationFilter<'_> {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        if !(vc.isSNP() || vc.isMNP()) {
            return Ok(0.);
        }
        let mut pairs = Vec::new();
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.engine.isTumor(g) {
                continue;
            }
            let posterior = self.artifactProbability(vc, g)?;
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            let alt = ad
                .iter()
                .copied()
                .fold(0i32, i32::wrapping_add)
                .wrapping_sub(index(ad, 0)?);
            pairs.push((alt, posterior));
        }
        Ok(weightedMedianPosteriorProbability(&mut pairs))
    }
}
impl Mutect2Filter for ReadOrientationFilter<'_> {
    fn filterName(&self) -> &'static str {
        keys::READ_ORIENTATION_ARTIFACT_FILTER_NAME
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[]
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::READ_ORIENTATION_QUAL_KEY)
    }
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_variant_filter::errorProbabilities(self, vc)
    }
}
