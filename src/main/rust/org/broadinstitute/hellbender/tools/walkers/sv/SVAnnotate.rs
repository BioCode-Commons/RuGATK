//! GATK-SV consequence annotation from local GTF and BED features.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::*,
    gtf_codec::{native::GtfIndexCodec, GencodeGtfFeature},
    simple_interval::SimpleInterval,
    sv_annotate_engine::{GTFIntervalTreesContainer, SVAnnotateEngine, Transcript},
    sv_annotation_utils::locatableToSVInterval,
    sv_call_record_utils::argument,
    sv_interval::SVInterval,
    sv_interval_tree::LabeledSVIntervalTree,
    variant_walker::native::user,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Locatable, SAMSequenceDictionary},
    tribble::{
        bed::BEDCodec,
        readers::{LineIteratorImpl, SynchronousLineReader},
        AbstractFeatureReader, NamedFeature,
    },
    variant::vcf::{VCFHeader, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::BTreeMap, ffi::OsStr, fs::File, process::ExitCode};
const PROTEIN_CODING_GTF_NAME: &str = "protein-coding-gtf";
const PROMOTER_WINDOW_NAME: &str = "promoter-window-length";
const NON_CODING_BED_NAME: &str = "non-coding-bed";
const MAX_BND_LEN_NAME: &str = "max-breakend-as-cnv-length";

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("variant", "V", false, false)
        .required()
        .taggable(),
    Spec::new("output", "O", false, false).taggable(),
    Spec::new(PROTEIN_CODING_GTF_NAME, "", false, false),
    Spec::new(PROMOTER_WINDOW_NAME, "", false, false),
    Spec::new(NON_CODING_BED_NAME, "", false, false),
    Spec::new(MAX_BND_LEN_NAME, "", false, false),
];
const ANNOTATIONS: &[(&str, &str)] = &[
    (LOF, "Gene(s) on which the SV is predicted to have a loss-of-function effect."),
    (INT_EXON_DUP, "Gene(s) on which the SV is predicted to result in intragenic exonic duplication without breaking any coding sequences."),
    (COPY_GAIN, "Gene(s) on which the SV is predicted to have a copy-gain effect."),
    (TSS_DUP, "Gene(s) for which the SV is predicted to duplicate the transcription start site."),
    (DUP_PARTIAL, "Gene(s) which are partially overlapped by an SV's duplication, but the transcription start site is not duplicated."),
    (INTRONIC, "Gene(s) where the SV was found to lie entirely within an intron."),
    (PARTIAL_EXON_DUP, "Gene(s) where the duplication SV has one breakpoint in the coding sequence."),
    (INV_SPAN, "Gene(s) which are entirely spanned by an SV's inversion."),
    (UTR, "Gene(s) for which the SV is predicted to disrupt a UTR."),
    (MSV_EXON_OVERLAP, "Gene(s) on which the multiallelic SV would be predicted to have a LOF, INTRAGENIC_EXON_DUP, COPY_GAIN, DUP_PARTIAL, TSS_DUP, or PARTIAL_EXON_DUP annotation if the SV were biallelic."),
    (PROMOTER, "Gene(s) for which the SV is predicted to overlap the promoter region."),
    (BREAKEND_EXON, "Gene(s) for which the SV breakend is predicted to fall in an exon."),
    (INTERGENIC, "SV does not overlap any protein-coding genes."),
    (NONCODING_SPAN, "Class(es) of noncoding elements spanned by SV."),
    (NONCODING_BREAKPOINT, "Class(es) of noncoding elements disrupted by SV breakpoint."),
    (NEAREST_TSS, "Nearest transcription start site to an intergenic variant."),
    (PARTIAL_DISPERSED_DUP, "Gene(s) overlapped partially by the duplicated interval involved in a dispersed duplication event in a complex SV."),
];
fn isNegativeStrand(transcript: &GencodeGtfFeature) -> bool {
    transcript.line.split('\t').nth(6) == Some("-")
}
fn getTranscriptionStartSite(transcript: &GencodeGtfFeature) -> i32 {
    if isNegativeStrand(transcript) {
        transcript.pos.getEnd()
    } else {
        transcript.pos.getStart()
    }
}
fn getPromoterInterval(transcript: &GencodeGtfFeature, window: i32) -> HtsResult<SimpleInterval> {
    let tss = getTranscriptionStartSite(transcript);
    let (left, right) = if isNegativeStrand(transcript) {
        (tss.wrapping_add(1), tss.wrapping_add(window))
    } else {
        (tss.wrapping_sub(window).max(1), tss - 1)
    };
    SimpleInterval::new(Some(transcript.pos.getContig()), left, right).map_err(internal)
}
fn source(name: &str) -> HtsResult<HtsPath> {
    let path = HtsPath::new(name).map_err(user)?;
    if !path.toPath().map_err(user)?.try_exists().map_err(user)? {
        return Err(user(format!(
            "Couldn't read file {}. Error was: It doesn't exist.",
            path.getURI()
        )));
    }
    Ok(path)
}
fn buildIntervalTreesFromGTF(
    name: &str,
    dictionary: &SAMSequenceDictionary,
    window: i32,
) -> HtsResult<GTFIntervalTreesContainer> {
    let path = source(name)?;
    let codec = GtfIndexCodec::forFile(name)
        .ok_or_else(|| user(format!("No suitable GTF codec for {name}")))?;
    let input = File::open(path.toPath().map_err(user)?).map_err(user)?;
    let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(input));
    let (mut transcripts, mut promoters, mut sites) =
        (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    codec.traverseTranscriptParts(&mut lines, |feature, parts| {
        let contig = dictionary.getSequenceIndex(feature.pos.getContig());
        if contig < 0 {
            return Ok(());
        }
        let gene = feature
            .attrs
            .get("gene_name")
            .ok_or_else(|| argument("Null object is not allowed here."))?;
        let key = locatableToSVInterval(&feature.pos, dictionary)?;
        let tss = getTranscriptionStartSite(feature);
        let parts = parts
            .iter()
            .map(|&(coding, start, end)| {
                (
                    coding,
                    SVInterval {
                        contig,
                        start,
                        end: end.wrapping_add(1),
                    },
                )
            })
            .collect();
        transcripts.insert(
            key,
            Transcript {
                gene: gene.clone(),
                tss,
                parts,
            },
        );
        sites.insert(
            SVInterval::new(contig, tss, tss.wrapping_add(1))?,
            gene.clone(),
        );
        promoters.insert(
            locatableToSVInterval(&getPromoterInterval(feature, window)?, dictionary)?,
            gene.clone(),
        );
        Ok(())
    })?;
    Ok(GTFIntervalTreesContainer {
        transcripts: LabeledSVIntervalTree::new(transcripts),
        promoters: LabeledSVIntervalTree::new(promoters),
        sites: LabeledSVIntervalTree::new(sites),
    })
}
fn buildIntervalTreeFromBED(
    name: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<LabeledSVIntervalTree<Option<String>>> {
    source(name)?;
    let mut reader =
        AbstractFeatureReader::getFeatureReaderWithRequirement(name, BEDCodec::new(), false)
            .map_err(user)?;
    let mut values = BTreeMap::new();
    {
        let mut rows = reader.iterator().map_err(user)?;
        for row in rows.by_ref() {
            let feature = row.map_err(user)?;
            let id = dictionary.getSequenceIndex(feature.getContig());
            if id < 0 {
                continue;
            }
            if let Ok(key) =
                SVInterval::new(id, feature.getStart(), feature.getEnd().wrapping_add(1))
            {
                values.insert(key, feature.getName().map(str::to_owned));
            }
        }
        rows.close();
    }
    reader.close().map_err(user)?;
    Ok(LabeledSVIntervalTree::new(values))
}
fn addAnnotationInfoKeysToHeader(header: &mut VCFHeader) -> HtsResult<()> {
    for &(name, description) in ANNOTATIONS {
        let line = if name == INTERGENIC {
            VCFInfoHeaderLine::new(name, 0, VCFHeaderLineType::Flag, description)
        } else {
            VCFInfoHeaderLine::new(
                name,
                VCFHeaderLineCount::UNBOUNDED,
                VCFHeaderLineType::String,
                description,
            )
        };
        header.addMetaDataLine(line.map_err(internal)?);
    }
    Ok(())
}
fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let nonnegative = |name: &str, default: i32| -> HtsResult<i32> {
        let Some(v) = args.get(name) else {
            return Ok(default);
        };
        let n = integer(name, v)?;
        if n < 0 {
            return Err(Failure(
                1,
                format!("Argument {name} has a bad value: {v}. minimum allowed value 0"),
            ));
        }
        Ok(n)
    };
    let window = nonnegative(PROMOTER_WINDOW_NAME, 1000)?;
    let maxBreakendLen = nonnegative(MAX_BND_LEN_NAME, -1)?;
    let (mut walker, _) = VariantWalkerBase::newWithReaderError(
        args,
        &mut Vec::new(),
        crate::multi_variant_walker_native::featureReaderError,
    )?;
    let mut header = VCFHeader::copy(walker.getHeaderForVariants());
    let dictionary = header
        .getSequenceDictionary()
        .map_err(internal)?
        .unwrap_or_default();
    let gtf = args
        .get(PROTEIN_CODING_GTF_NAME)
        .map(|path| buildIntervalTreesFromGTF(path, &dictionary, window))
        .transpose()?;
    let bed = args
        .get(NON_CODING_BED_NAME)
        .map(|path| buildIntervalTreeFromBED(path, &dictionary))
        .transpose()?;
    let path = args
        .get("output")
        .ok_or_else(|| argument("Null object is not allowed here."))?;
    let mut writer = walker.createVCFWriterAt(args, path)?;
    addAnnotationInfoKeysToHeader(&mut header)?;
    let engine = SVAnnotateEngine {
        dictionary,
        gtf,
        bed,
        maxBreakendLen,
    };
    let result = writer
        .writeHeader(&header)
        .map_err(writerError)
        .and_then(|()| {
            walker.traverse(|vc| {
                writer
                    .add(engine.createAnnotatedStructuralVariantContext(vc)?)
                    .map_err(writerError)
            })
        });
    result
        .and(writer.close().map_err(internal))
        .and(walker.close())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
