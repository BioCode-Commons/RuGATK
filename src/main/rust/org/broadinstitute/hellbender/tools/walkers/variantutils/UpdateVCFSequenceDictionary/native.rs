//! UpdateVCFSequenceDictionary, using the selected dictionary for both
//! interval resolution and output indexing as well as the VCF header.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli_with_usage, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{reference::ReferenceSequenceFileFactory, SAMSequenceDictionary, SAMSequenceRecord},
    variant::{
        utils::SAMSequenceDictionaryExtractor,
        variantcontext::{writer::VariantContextWriter, VariantContext},
        vcf::VCFHeader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, fs::File, process::ExitCode};

const DICTIONARY_ARGUMENT_NAME: &str = "source-dictionary";
const REPLACE_ARGUMENT_NAME: &str = "replace";
const OPTIONS: &[Spec<'static>] = &[
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(DICTIONARY_ARGUMENT_NAME, "", false, false).taggable(),
    Spec::new(REPLACE_ARGUMENT_NAME, "", true, false),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
];

pub(crate) fn getMasterSequenceDictionary(raw: &str) -> HtsResult<SAMSequenceDictionary> {
    let path = HtsPath::new(raw).map_err(user)?;
    let file = File::open(path.toPath().map_err(user)?).map_err(|_|
        user(format!("Couldn't read file {raw}. Error was: Can't create input stream")))?;
    ReferenceSequenceFileFactory::loadDictionary(file).map_err(user)?
        .ok_or_else(|| user(format!("Could not read sequence dictionary from given fasta file {raw}")))
}

fn getBestAvailableSequenceDictionary(
    args: &ParsedArguments<'_>,
    master: Option<&SAMSequenceDictionary>,
    reference: Option<&SAMSequenceDictionary>,
) -> HtsResult<SAMSequenceDictionary> {
    let source = args.get(DICTIONARY_ARGUMENT_NAME);
    let result = if let Some(raw) = source {
        if master.is_some() {
            return Err(Failure(1, format!("Only one of sequence-dictionary or {DICTIONARY_ARGUMENT_NAME} may be specified on the command line")));
        }
        let path = HtsPath::new(raw).map_err(user)?;
        SAMSequenceDictionaryExtractor::extractDictionary(path.toPath().map_err(user)?)
            .map_err(|e| {
                if e.get_ref().is_some_and(|cause| cause.is::<ruhtsjdk::htsjdk::samtools::SAMException>()) {
                    exception("htsjdk.samtools.SAMException", e)
                } else { internal(e) }
            })?
            .filter(|d| !d.getSequences().is_empty())
            .ok_or_else(|| Failure(1, format!("Illegal argument value: The specified dictionary source has an empty or invalid sequence dictionary: {raw}")))?
    } else if let Some(d) = master {
        if warnEnabled() {
            eprintln!("WARN  UpdateVCFSequenceDictionary - Using the dictionary supplied via the sequence-dictionary argument");
        }
        d.clone()
    } else if let Some(d) = reference {
        d.clone()
    } else {
        return Err(Failure(1, format!("Argument {DICTIONARY_ARGUMENT_NAME} was missing: A dictionary source file or reference file must be provided")));
    };
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        let missing = result.getSequences().iter()
            .filter(|r| r.getSequenceLength() == SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH)
            .filter_map(SAMSequenceRecord::getSequenceName)
            .take(20).collect::<Vec<_>>();
        if !missing.is_empty() {
            let raw = source.ok_or_else(|| exception("java.lang.NullPointerException",
                "Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()\" because \"this.dictionarySource\" is null"))?;
            return Err(user(format!("GATK SequenceDictionaryValidation requires all contigs in the dictionary to have lengths associated with them.  \nOne or more contigs in the dictionary from {raw} are missing contig lengths.\nThe following contigs are missing lengths: {}", missing.join(","))));
        }
    }
    Ok(result)
}

fn apply(
    vc: VariantContext,
    source: &SAMSequenceDictionary,
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    let contig = vc.getContig();
    let record = source.getSequence(contig).ok_or_else(|| Failure(1, format!(
        "Illegal argument value: The input variant file contains a variant (ID: \"{}\") with a reference to a sequence (\"{contig}\") that is not present in the provided dictionary",
        vc.getID()
    )))?;
    if vc.getEnd() > record.getSequenceLength() {
        return Err(Failure(1, format!(
            "Illegal argument value: The input variant file contains a variant (ID: \"{}\") with a reference to a sequence (\"{contig}\") that ends at a position ({}) that exceeds the length of that sequence ({}) in the provided dictionary",
            vc.getID(), vc.getEnd(), record.getSequenceLength()
        )));
    }
    writer.add(vc).map_err(writerError)
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let master = args.get("sequence-dictionary").map(getMasterSequenceDictionary).transpose()?;
    let mut walker = VariantWalkerBase::newWithDictionary(args, &mut Vec::new(), master.as_ref(),
        |_, reference| getBestAvailableSequenceDictionary(args, master.as_ref(), reference).map(Some))?;
    let inputHeader = walker.getHeaderForVariants();
    let mut outputHeader = VCFHeader::fromMetaDataAndSamples(
        inputHeader.getMetaDataInInputOrder(), inputHeader.getGenotypeSamples().to_vec(),
    ).map_err(internal)?;
    let mut lines = Vec::new();
    getDefaultToolVCFHeaderLines(&mut lines, args, "UpdateVCFSequenceDictionary", &[
        ("output", None), (DICTIONARY_ARGUMENT_NAME, None), (REPLACE_ARGUMENT_NAME, Some("false")),
    ])?;
    for line in lines { outputHeader.addMetaDataLine(line); }
    // A dictionary obtained from the index alone does not require --replace.
    if !enabled(args, REPLACE_ARGUMENT_NAME, false)
        && inputHeader.getSequenceDictionary().map_err(user)?.is_some_and(|d| !d.getSequences().is_empty())
    {
        return Err(Failure(1, format!("Illegal argument value: The input variant file drivingVariantFile already contains a sequence dictionary. Use {REPLACE_ARGUMENT_NAME} to force the dictionary to be replaced.")));
    }
    let source = walker.getBestAvailableSequenceDictionary().ok_or_else(|| internal("Missing validated dictionary"))?.clone();
    outputHeader.setSequenceDictionary(&source).map_err(internal)?;
    let mut writer = walker.createVCFWriter(args)?;
    let status = writer.writeHeader(&outputHeader).map_err(writerError)
        .and_then(|()| walker.traverse(|vc| apply(vc, &source, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_usage("UpdateVCFSequenceDictionary", args, OPTIONS, execute)
}
