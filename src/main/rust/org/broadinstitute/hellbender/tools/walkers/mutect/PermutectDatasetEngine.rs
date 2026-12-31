//! Permutect dataset records for already called Mutect2 variants.
//! The native assembly and read feature routines operate on borrowed evidence.
#![allow(non_snake_case)]

use crate::{
    annotation_utils_native::{formatThreeDecimals, formatTwoDecimals},
    assembly_complexity::{self, AssemblyComplexity, HaplotypeRef},
    failure::{Failure, HtsResult},
    featurized_read_sets::{getReadVectors, ReadEvidence, ReadVector, ShuffleSource},
    gatk_vcf_constants as keys,
    m2_argument_collection::PermutectDatasetMode,
    mutect2_filtering_engine_native::Mutect2FilteringEngine,
    queryname_sam::{exception, unsupported},
    reference_confidence_variant_context_merger_native::remapAlleles,
    simple_interval::SimpleInterval,
    somatic_clustering_model::ln,
    variant_context_getters_native::attributeValueToDoubleArray,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMSequenceDictionary},
    variant::variantcontext::{Allele, VariantContext},
};
use rupicard_jdk::java::util::{hash_map::HashMap as JavaMap, random::Random};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub const CAPACITY: usize = 100000;
const RARE_POPAF_THRESHOLD: f64 = 5.9;
const COMMON_POPAF_THRESHOLD: f64 = 1.0;
const TLOD_THRESHOLD: f64 = 6.0;
const NUM_EXTRA_FEATURES: usize = 5;

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy)]
enum VariantType {
    SNV,
    INSERTION,
    DELETION,
}
#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Label {
    ARTIFACT,
    VARIANT,
    UNLABELED,
    IGNORE,
}

/// Read order follows each Java sample set and the bestAllelesBreakingTies
/// iteration inside each sample. The independent fragment-haplotype assignments
/// are passed to addData as an iterator, including non-informative assignments.
pub struct DatasetEvidence<'a> {
    pub tumorSamples: &'a HashSet<String>,
    pub likelihoodAlleles: &'a [Allele],
    pub normalReads: &'a [ReadEvidence<'a>],
    pub tumorReads: &'a [ReadEvidence<'a>],
    pub haplotypes: &'a [HaplotypeRef<'a>],
    pub referenceIndex: Option<usize>,
}

pub struct PermutectDatasetEngine<'a> {
    sequenceDictionary: std::borrow::Cow<'a, SAMSequenceDictionary>,
    readGroupIndices: HashMap<String, i32>,
    readGroupOrder: JavaMap<String, ()>,
    maxRefCount: i32,
    maxAltCount: i32,
    printWriter: BufWriter<File>,
    contigPrintWriter: BufWriter<File>,
    readGroupPrintWriter: BufWriter<File>,
    nonArtifactPerArtifact: i32,
    trainingMode: bool,
    normalSamples: HashSet<String>,
    // The Java queues only use size(), isEmpty(), addAll and poll().
    // The value returned by poll() is discarded in GATK 4.7.0.0.
    unmatchedArtifactAltCounts: [usize; 3],
    random: Random,
}

fn createWriter(path: &Path) -> HtsResult<BufWriter<File>> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|_| Failure(2, "Bad input: Could not create dataset file writer".into()))
}

fn sumADsOverSamples(vc: &VariantContext, samples: &HashSet<String>) -> HtsResult<Vec<i32>> {
    let n = vc.getAlleles().len();
    let mut counts = vec![0i32; n];
    for g in vc.getGenotypes().iterator().map_err(internal)? {
        if !g.getSampleName().is_some_and(|s| samples.contains(s)) {
            continue;
        }
        let ad = g.getAD().ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Cannot load from int array because \"ad\" is null",
            )
        })?;
        if ad.len() < n {
            return Err(indexError(ad.len(), ad.len()));
        }
        for (count, x) in counts.iter_mut().zip(ad) {
            *count = count.wrapping_add(*x)
        }
    }
    Ok(counts)
}
fn indexError(index: usize, n: usize) -> Failure {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {n}"),
    )
}
fn sum(v: &[i32]) -> i32 {
    v.iter().copied().fold(0, i32::wrapping_add)
}
fn at(values: Option<&[f64]>, index: usize, name: &str) -> HtsResult<f64> {
    let v = values.ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            format!("Cannot load from double array because \"{name}\" is null"),
        )
    })?;
    v.get(index)
        .copied()
        .ok_or_else(|| indexError(index, v.len()))
}
fn lodAt(values: &[Option<f64>], index: usize) -> HtsResult<f64> {
    Ok(values
        .get(index)
        .ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", values.len()),
            )
        })?
        .unwrap_or(0.0))
}

fn variantFeatures(
    index: usize,
    assembly: &AssemblyComplexity,
    tlod: f64,
    altCount: i32,
) -> [f64; NUM_EXTRA_FEATURES] {
    let counts = &assembly.equivalenceCounts;
    let total = counts.iter().map(|x| f64::from(*x)).sum::<f64>();
    let fraction = |i: usize| counts.get(i).map_or(0., |v| f64::from(*v) / total);
    [
        fraction(1),
        fraction(2),
        assembly.editDistances[index] as f64,
        assembly.haplotypeDominance[index],
        if altCount == 0 {
            0.
        } else {
            tlod / altCount as f64
        },
    ]
}

/// PrintWriter swallows IOExceptions, including those during close().
/// Creation failures, in contrast, are UserException.BadInput.
fn integerString(writer: &mut BufWriter<File>, read: &ReadVector) {
    for (i, x) in read.iter().enumerate() {
        if i > 0 {
            let _ = writer.write_all(b" ");
        }
        if let Some(n) = x {
            let _ = write!(writer, "{n}");
        } else {
            let _ = writer.write_all(b"null");
        }
    }
    let _ = writer.write_all(b"\n");
}

impl<'a> PermutectDatasetEngine<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        datasetFile: &Path,
        trainingMode: bool,
        maxRefCount: i32,
        maxAltCount: i32,
        nonArtifactPerArtifact: i32,
        normalSamples: HashSet<String>,
        header: &SAMFileHeader,
        sequenceDictionary: &'a SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        Self::withDictionary(
            datasetFile,
            trainingMode,
            maxRefCount,
            maxAltCount,
            nonArtifactPerArtifact,
            normalSamples,
            header,
            std::borrow::Cow::Borrowed(sequenceDictionary),
        )
    }
    #[allow(clippy::too_many_arguments)]
    fn withDictionary(
        datasetFile: &Path,
        trainingMode: bool,
        maxRefCount: i32,
        maxAltCount: i32,
        nonArtifactPerArtifact: i32,
        normalSamples: HashSet<String>,
        header: &SAMFileHeader,
        sequenceDictionary: std::borrow::Cow<'a, SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        let printWriter = createWriter(datasetFile)?;
        let contigPrintWriter = createWriter(&datasetFile.with_file_name("contigs.table"))?;
        let readGroupPrintWriter = createWriter(&datasetFile.with_file_name("read-groups.table"))?;
        let mut readGroupIndices = HashMap::new();
        let mut readGroupOrder = JavaMap::new();
        for (index, group) in header.getReadGroups().iter().enumerate() {
            let id = group
                .getReadGroupId()
                .ok_or_else(|| unsupported("Permutect requires named read groups"))?;
            readGroupIndices.insert(id.to_owned(), index as i32);
            readGroupOrder.put(id.to_owned(), ()).map_err(internal)?;
        }
        Ok(Self {
            sequenceDictionary,
            readGroupIndices,
            readGroupOrder,
            maxRefCount,
            maxAltCount,
            printWriter,
            contigPrintWriter,
            readGroupPrintWriter,
            nonArtifactPerArtifact,
            trainingMode,
            normalSamples,
            unmatchedArtifactAltCounts: [0; 3],
            random: Random::new(1),
        })
    }

    /// refBases is exactly the string returned by ReferenceBases.annotate.
    /// None is distinct from a supplied truth input without an overlapping record.
    #[allow(clippy::too_many_arguments)]
    pub fn addData(
        &mut self,
        refBases: &str,
        vc: &VariantContext,
        truthVCs: Option<&[VariantContext]>,
        evidence: &DatasetEvidence<'_>,
        bestAlleles: impl IntoIterator<Item = usize>,
        mode: PermutectDatasetMode,
        shuffle: &mut impl ShuffleSource,
        mut warn: impl FnMut(&str),
    ) -> HtsResult<()> {
        let refAllele = vc.getReference().getBaseString();
        let contigIndex = self.sequenceDictionary.getSequenceIndex(vc.getContig());
        let position = vc.getStart();
        let popafs = attributeValueToDoubleArray(
            vc.getAttribute(keys::POPULATION_AF_KEY),
            keys::POPULATION_AF_KEY,
            -1.,
        )?;
        let tumorLods = Mutect2FilteringEngine::getTumorLogOdds(vc)?;
        let blacklisted = vc.hasAttribute(keys::IN_PON_KEY);
        let tumorADs = sumADsOverSamples(vc, evidence.tumorSamples)?;
        let normalADs = sumADsOverSamples(vc, &self.normalSamples)?;
        let tumorDepth = sum(&tumorADs);
        let normalDepth = sum(&normalADs);
        let hasNormal = normalDepth > 0;

        let mut longest = vc.getReference();
        for truth in truthVCs.unwrap_or_default() {
            if truth.getReference().length() > longest.length() {
                longest = truth.getReference();
            }
        }
        let remapped = remapAlleles(vc, longest)?;
        let mut truthAlleles = HashSet::new();
        for truth in truthVCs
            .unwrap_or_default()
            .iter()
            .filter(|v| !v.isFiltered())
        {
            truthAlleles.extend(remapAlleles(truth, longest)?.iter().cloned());
        }

        let mut labels = Vec::with_capacity(vc.getAlternateAlleles().len());
        let mut overrides = HashMap::new();
        for (n, allele) in vc.getAlternateAlleles().iter().enumerate() {
            let inTruth = truthAlleles.contains(&remapped[n + 1]);
            if !self.trainingMode {
                labels.push(if truthVCs.is_none() {
                    Label::UNLABELED
                } else if inTruth {
                    Label::VARIANT
                } else {
                    Label::ARTIFACT
                });
                continue;
            }
            let af = tumorADs[n + 1] as f64 / tumorDepth as f64;
            let naf = if hasNormal {
                normalADs[n + 1] as f64 / normalDepth as f64
            } else {
                0.
            };
            let variantType = match allele.getBaseString().len().cmp(&refAllele.len()) {
                std::cmp::Ordering::Equal => VariantType::SNV,
                std::cmp::Ordering::Greater => VariantType::INSERTION,
                std::cmp::Ordering::Less => VariantType::DELETION,
            };
            let queue = &mut self.unmatchedArtifactAltCounts[variantType as usize];
            let lod = at(tumorLods.as_deref(), n, "tumorLods")?;
            let likelySeqError = lod < TLOD_THRESHOLD;
            let definiteGermline = !likelySeqError
                && at(popafs.as_deref(), n, "popafs")? < COMMON_POPAF_THRESHOLD
                && af > 0.35
                && (!hasNormal || naf > 0.35);
            let trueVariant = if truthVCs.is_some() {
                inTruth
            } else {
                definiteGermline
            };
            let probableArtifact = !likelySeqError
                && if truthVCs.is_some() {
                    !inTruth
                } else {
                    af < 0.2 && at(popafs.as_deref(), n, "popafs")? > RARE_POPAF_THRESHOLD
                };
            labels.push(if probableArtifact {
                if *queue > 9 * CAPACITY / 10 {
                    Label::IGNORE
                } else if af < 0.3 {
                    let extra = usize::try_from(self.nonArtifactPerArtifact).map_err(|_| {
                        exception(
                            "java.lang.IllegalArgumentException",
                            format!("List length = {}", self.nonArtifactPerArtifact),
                        )
                    })?;
                    if extra > CAPACITY - *queue {
                        *queue = CAPACITY;
                        return Err(exception("java.lang.IllegalStateException", "Queue full"));
                    }
                    *queue += extra;
                    Label::ARTIFACT
                } else {
                    Label::UNLABELED
                }
            } else if trueVariant && *queue != 0 {
                *queue -= 1;
                // Random.nextInt(5,20) uses the non-power-of-two bounded draw.
                overrides.insert(
                    allele.clone(),
                    5 + ShuffleSource::nextInt(&mut self.random, 15)?,
                );
                Label::VARIANT
            } else if lod > 5. && blacklisted {
                Label::ARTIFACT
            } else if lod > 4. && af < 0.3 {
                Label::UNLABELED
            } else {
                Label::IGNORE
            });
        }
        if self.trainingMode && labels.iter().all(|label| *label == Label::IGNORE) {
            return Ok(());
        }
        let assembly = assembly_complexity::annotate(
            position,
            vc.getReference(),
            vc.getAlternateAlleles(),
            evidence.haplotypes,
            evidence.referenceIndex,
            bestAlleles,
            false,
        )?;
        let interval =
            SimpleInterval::new(Some(vc.getContig()), position, vc.getEnd()).map_err(internal)?;
        // Although normal vectors are not printed, their shuffle draws, warnings
        // and error behavior affect subsequent tumor calls.
        getReadVectors(
            &interval,
            vc.getAlleles(),
            evidence.likelihoodAlleles,
            evidence.normalReads,
            self.maxRefCount,
            self.maxAltCount,
            &HashMap::new(),
            mode,
            &self.readGroupIndices,
            shuffle,
            &mut warn,
        )?;
        let tumorVectors = getReadVectors(
            &interval,
            vc.getAlleles(),
            evidence.likelihoodAlleles,
            evidence.tumorReads,
            self.maxRefCount,
            self.maxAltCount,
            &overrides,
            mode,
            &self.readGroupIndices,
            shuffle,
            &mut warn,
        )?;
        let tumorRef = &tumorVectors[0];
        let tlods = vc
            .getAttributeAsDoubleList(keys::TUMOR_LOG_10_ODDS_KEY, 0.)
            .map_err(internal)?;
        let mut nalods = None;
        for (n, label) in labels.into_iter().enumerate() {
            if label == Label::IGNORE {
                continue;
            }
            let tlod = lodAt(&tlods, n)?;
            let altAllele = vc.getAlternateAlleles()[n].getBaseString();
            let features = variantFeatures(n, &assembly, tlod, tumorADs[n + 1]);
            let tumorAlt = &tumorVectors[n + 1];
            let out = &mut self.printWriter;
            let _ = writeln!(
                out,
                "{label:?}\n{contigIndex}:{position},{refAllele}->{altAllele}\n{refBases}"
            );
            for (i, value) in features.into_iter().enumerate() {
                if i != 0 {
                    let _ = out.write_all(b" ");
                }
                // numberString converts through Number.floatValue before %f.
                let _ = out.write_all(formatTwoDecimals(f64::from(value as f32)).as_bytes());
            }
            let _ = writeln!(out, "\n{} {} 0 0", tumorRef.len(), tumorAlt.len());
            for v in tumorRef.iter().chain(tumorAlt) {
                integerString(out, v);
            }
            let _ = writeln!(
                out,
                "{} {} {} {}",
                tumorDepth,
                tumorADs[n + 1],
                normalDepth,
                normalADs[n + 1]
            );
            let seqError = |lod: f64, depth: i32| {
                formatThreeDecimals(
                    -(lod * std::f64::consts::LN_10) - ln(depth.wrapping_add(1) as f64),
                )
            };
            let _ = writeln!(out, "{}", seqError(tlod, tumorDepth));
            let nalod = if self.normalSamples.is_empty() {
                0.
            } else {
                if nalods.is_none() {
                    nalods = Some(
                        vc.getAttributeAsDoubleList(keys::NORMAL_ARTIFACT_LOG_10_ODDS_KEY, 0.)
                            .map_err(internal)?,
                    );
                }
                lodAt(nalods.as_deref().unwrap_or_default(), n)?
            };
            let _ = writeln!(out, "{}", seqError(nalod, normalDepth));
        }
        Ok(())
    }

    pub fn close(mut self) -> HtsResult<()> {
        drop(self.printWriter);
        for seq in self.sequenceDictionary.getSequences() {
            let _ = writeln!(
                self.contigPrintWriter,
                "{}\t{}",
                seq.getSequenceName().unwrap_or("null"),
                seq.getSequenceIndex()
            );
        }
        for key in self.readGroupOrder.keySet().map_err(internal)? {
            let _ = writeln!(
                self.readGroupPrintWriter,
                "{}\t{}",
                key, self.readGroupIndices[key]
            );
        }
        Ok(())
    }
}

#[path = "PermutectDatasetEngine/writers.rs"]
mod writers;
pub(crate) use writers::Datasets;
