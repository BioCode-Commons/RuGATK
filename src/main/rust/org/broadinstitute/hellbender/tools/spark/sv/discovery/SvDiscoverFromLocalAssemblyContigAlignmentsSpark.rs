//! Discovery from aligned assembly contigs on the local Spark backend.
#![allow(non_snake_case)]
use crate::{
    annotated_variant_producer::filterMergedVariantList,
    cpx_interpreter,
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    segmented_cpx_extractor,
    sv_assembly_contig_alignments_rdd_processor::createOptimalCoverageAlignmentSetsForContigs,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData as Metadata,
    sv_discovery_utils::TruthEvaluation,
    sv_fine_tuned_alignments::{
        AlignmentSignatureBasicType as Signature,
        AssemblyContigWithFineTunedAlignments as Contig,
        ReasonForAlignmentClassificationFailure as Reason,
    },
    sv_simple_novel_adjacency_interpreter,
    sv_vcf_writer::writeVCF,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMFileWriterFactory, SAMRecord, SortOrder},
    variant::variantcontext::VariantContext as Record,
};
use std::{collections::{HashMap, HashSet}, sync::Arc};

pub const SIMPLE_CHIMERA_VCF_FILE_NAME: &str = "NonComplex.vcf";
pub const COMPLEX_CHIMERA_VCF_FILE_NAME: &str = "Complex.vcf";
pub const REINTERPRETED_1_SEG_CALL_VCF_FILE_NAME: &str = "cpx_reinterpreted_simple_1_seg.vcf";
pub const REINTERPRETED_MULTI_SEG_CALL_VCF_FILE_NAME: &str = "cpx_reinterpreted_simple_multi_seg.vcf";
pub const MERGED_VCF_FILE_NAME: &str = "merged_simple.vcf";

#[derive(Default)]
pub struct AssemblyContigsClassifiedByAlignmentSignatures {
    pub unknown: Vec<Contig>,
    pub simple: Vec<Contig>,
    pub complex: Vec<Contig>,
}

impl AssemblyContigsClassifiedByAlignmentSignatures {
    pub fn new(input: Vec<Contig>) -> Self {
        let mut groups = Self::default();
        for contig in input {
            match contig.getAlignmentSignatureBasicType() {
                Signature::UNKNOWN => groups.unknown.push(contig),
                Signature::SIMPLE_CHIMERA => groups.simple.push(contig),
                Signature::COMPLEX => groups.complex.push(contig),
                Signature::NORMAL => {}
            }
        }
        groups
    }
    pub fn getContigsWithSignatureClassifiedAsUnknown(&self) -> &[Contig] { &self.unknown }
    pub fn getContigsWithSignatureClassifiedAsSimpleChimera(&self) -> &[Contig] { &self.simple }
    pub fn getContigsWithSignatureClassifiedAsComplex(&self) -> &[Contig] { &self.complex }

    fn writeSAMfilesForUnknown(&self, prefix: &str, input: &[SAMRecord], header: &SAMFileHeader) -> HtsResult<()> {
        fn failure(e: impl std::fmt::Display) -> Failure { Failure(3, e.to_string()) }
        let mut byName = HashMap::new();
        for tig in &self.unknown {
            byName.insert(tig.getContigName(), tig.getReasonForAlignmentClassificationFailure()?);
        }
        // Retain secondary records from the original traversal for these names.
        let mut selected = Vec::new();
        for read in input {
            if let Some(name) = read.tryGetReadName().map_err(failure)? {
                if let Some(reason) = byName.get(name) {
                    selected.push((name, *reason, read));
                }
            }
        }
        selected.sort_by(|a,b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        let mut cloned = header.tryClone().map_err(failure)?;
        cloned.setSortOrder(SortOrder::queryname);
        let shared = Arc::new(cloned);
        let mut factory = SAMFileWriterFactory::new();
        factory.setCreateIndex(true);
        let mut writers = Vec::new();
        let result = (|| -> HtsResult<()> {
            for label in ["AMBIGUOUS", "INCOMPLETE", "UNINFORMATIVE"] {
                let output = format!("{prefix}{label}.bam");
                writers.push(factory.makeSAMOrBAMWriter(shared.clone(), true, output).map_err(failure)?);
            }
            for (_, reason, read) in selected {
                let index = match reason {
                    Reason::AMBIGUOUS => 0,
                    Reason::INCOMPLETE => 1,
                    Reason::UNINFORMATIVE => 2,
                };
                writers[index].addAlignment(read.deepCopy().map_err(failure)?).map_err(failure)?;
            }
            Ok(())
        })();
        let mut result = result;
        for writer in &mut writers {
            let close = writer.close().map_err(failure);
            result = result.and(close);
        }
        result
    }
}

pub fn preprocess<F>(
    metadata: &Metadata<'_, '_, F>, input: &[SAMRecord], names: Option<&HashSet<&str>>,
) -> HtsResult<AssemblyContigsClassifiedByAlignmentSignatures> {
    let contigs = createOptimalCoverageAlignmentSetsForContigs(
        input, metadata.getReferenceData().getCanonicalChromosomesBroadcast(),
        0.0, names, metadata.getToolLogger(),
    )?;
    if let Some(log) = metadata.getToolLogger() {
        log(&format!("{} contigs with chimeric alignments potentially giving SV signals.", contigs.len()));
    }
    Ok(AssemblyContigsClassifiedByAlignmentSignatures::new(contigs))
}

fn write<F>(
    metadata: &Metadata<'_, '_, F>, suffix: &str, variants: Vec<Record>, report: bool,
) -> HtsResult<()> {
    let mut logger = metadata.getToolLogger().filter(|_| report);
    writeVCF(
        variants, &format!("{}{suffix}", metadata.getOutputPath()),
        metadata.getReferenceData().getReferenceSequenceDictionaryBroadcast(),
        metadata.getDefaultToolVCFHeaderLines().iter().cloned(),
        logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
    )
}

fn extractSimpleVariants<F>(
    metadata: &Metadata<'_, '_, F>, contigs: &[Contig], truth: Option<TruthEvaluation<'_>>, debug: bool,
) -> HtsResult<Vec<Record>> {
    let simple = sv_simple_novel_adjacency_interpreter::makeInterpretation(contigs, metadata, truth)?;
    write(metadata, SIMPLE_CHIMERA_VCF_FILE_NAME, simple.clone(), debug)?;
    Ok(simple)
}

fn extractCpxVariants<F>(
    metadata: &Metadata<'_, '_, F>, contigs: &[Contig], raw: &[SAMRecord],
    truth: Option<TruthEvaluation<'_>>, debug: bool,
) -> HtsResult<Vec<Record>> {
    let data = metadata.getReferenceData();
    let reference = data.getReferenceBroadcast();
    let complex = cpx_interpreter::makeInterpretation(
        contigs, data.getReferenceSequenceDictionaryBroadcast(),
        |span| Ok(reference.getBases(span)?.as_ref().to_vec()),
    )?;
    write(metadata, COMPLEX_CHIMERA_VCF_FILE_NAME, complex.clone(), debug)?;
    let result = segmented_cpx_extractor::extract(&complex, metadata, raw, truth)?;
    let merged = result.getMergedReinterpretedCalls();
    write(metadata, REINTERPRETED_1_SEG_CALL_VCF_FILE_NAME, result.reInterpretZeroOrOneSegmentCalls, debug)?;
    write(metadata, REINTERPRETED_MULTI_SEG_CALL_VCF_FILE_NAME, result.reInterpretMultiSegmentsCalls, debug)?;
    Ok(merged)
}

pub fn dispatchJobs<F>(
    metadata: &Metadata<'_, '_, F>, groups: &AssemblyContigsClassifiedByAlignmentSignatures,
    input: &[SAMRecord], truth: Option<TruthEvaluation<'_>>, debug: bool, writeSAM: bool,
) -> HtsResult<Vec<Record>> {
    let mut calls = extractSimpleVariants(metadata, &groups.simple, truth, debug)?;
    calls.extend(extractCpxVariants(metadata, &groups.complex, input, truth, debug)?);
    if writeSAM {
        groups.writeSAMfilesForUnknown(metadata.getOutputPath(), input,
                                       metadata.getSampleSpecificData().getHeaderBroadcast())?;
    }
    // The original extractInversions returns an empty list. Keep calls already
    // emitted by the simple and complex interpreters without adding a second copy.
    Ok(calls)
}

pub fn runTool<F>(
    metadata: &Metadata<'_, '_, F>, input: &[SAMRecord], truth: Option<TruthEvaluation<'_>>,
    debug: bool, writeSAM: bool,
) -> HtsResult<()> {
    let groups = preprocess(metadata, input, None)?;
    let calls = dispatchJobs(metadata, &groups, input, truth, debug, writeSAM)?;
    drop(groups);
    let filtered = filterMergedVariantList(calls, metadata.getDiscoverStageArgs())?;
    write(metadata, MERGED_VCF_FILE_NAME, filtered, true)
}

pub(crate) fn run_cli_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
    use crate::discover_variants_from_contig_alignments_sam_spark::{runMode, Mode};
    runMode(Mode::LocalAssembly, args)
}
