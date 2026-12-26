//! Local SVStratify traversal. Keep the driving VC intact for output and
//! inspect only its site fields when building the classification record.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatksv_vcf_constants::STRATUM_INFO_KEY,
    multi_variant_input_argument_collection::VARIANT,
    multi_variant_walker_native::MultiVariantWalker,
    required_interval_argument_collection::resolveIntervals,
    sv_call_record_utils::{argument, create},
    sv_stratification_arguments::{
        SVStratificationEngineArgumentsCollection as Thresholds, CONFIG, NAMES, TRACKS,
    },
    sv_stratification_engine::{gatk, SVStratificationEngine},
    update_vcf_sequence_dictionary_native::getMasterSequenceDictionary,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, VariantAttribute as Value, VariantContext as VC,
            VariantContextBuilder as Builder,
        },
        vcf::{VCFHeader, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsStr, path::Path, process::ExitCode};

pub(crate) const DEFAULT_STRATUM: &str = "default";
const SPLIT: &str = "split-output";
const MULTIPLE: &str = "allow-multiple-matches";
const OPTIONS: &[Spec<'static>] = &[
    VARIANT,
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("output-prefix", "", false, false),
    Spec::new(MULTIPLE, "", true, false),
    Spec::new(SPLIT, "", true, false),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
];

pub(crate) fn loadStratificationConfig(
    args: &ParsedArguments,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<SVStratificationEngine> {
    if args.values(TRACKS).len() != args.values(NAMES).len() {
        return Err(argument("Arguments --track-name and --track-intervals must be specified the same number of times."));
    }
    // Reference tracks are loaded with default UNION/ALL and zero padding,
    // independently of the interval constraints on the driving variants.
    let empty = CommandLineArgumentParser::new(&[])
        .parseArguments(&[])
        .map_err(internal)?;
    let mut tracks = HashMap::new();
    for (name, path) in args.values(NAMES).iter().zip(args.values(TRACKS)) {
        let ranges = resolveIntervals(&[path.as_str()], &empty, dictionary)?;
        if tracks.insert(name.to_owned(), ranges).is_some() {
            return Err(user(format!(
                "Bad input: Duplicate track name was specified: {name}"
            )));
        }
    }
    let conf = HtsPath::new(args.get(CONFIG).ok_or("Missing config")?).map_err(user)?;
    let engine = SVStratificationEngine::create(&tracks, conf.toPath().map_err(user)?)?;
    if engine.getStrata().any(|name| name == DEFAULT_STRATUM) {
        return Err(user(
            "Bad input: Stratification configuration contains entry with reserved ID \"default\"",
        ));
    }
    Ok(engine)
}

pub(crate) fn addStratifyMetadata(header: &mut VCFHeader) -> HtsResult<()> {
    header.addMetaDataLine(
        VCFInfoHeaderLine::new(
            STRATUM_INFO_KEY,
            VCFHeaderLineCount::UNBOUNDED,
            VCFHeaderLineType::String,
            "Stratum ID",
        )
        .map_err(internal)?,
    );
    Ok(())
}
type Writers = HashMap<String, Box<dyn VariantContextWriter>>;
fn initializeWriters(
    writers: &mut Writers,
    args: &ParsedArguments,
    header: &VCFHeader,
    master: &SAMSequenceDictionary,
    engine: &SVStratificationEngine,
    split: bool,
) -> HtsResult<()> {
    let raw = args.get("output").ok_or("Missing output")?;
    let mut createGroupWriter = |name: &str, output: &str| -> HtsResult<()> {
        let mut writer = VariantWalkerBase::createVCFWriterWithDictionary(
            args,
            &mut Some(master.clone()),
            output,
        )?;
        writer.writeHeader(header).map_err(writerError)?;
        writers.insert(name.to_owned(), writer);
        Ok(())
    };
    if split {
        let prefix = args
            .get("output-prefix")
            .ok_or_else(|| argument("Argument --output-prefix required if using --split-output"))?;
        if !Path::new(raw).is_dir() {
            return Err(argument(
                "Argument --output must be a directory if using split-output",
            ));
        }
        for name in std::iter::once(DEFAULT_STRATUM).chain(engine.getStrata()) {
            let path = Path::new(raw).join(format!("{prefix}.{name}.vcf.gz"));
            createGroupWriter(name, path.to_str().ok_or("Invalid output path")?)?;
        }
    } else {
        createGroupWriter(DEFAULT_STRATUM, raw)?;
    }
    Ok(())
}

fn annotate<'a>(
    vc: &VC,
    master: &SAMSequenceDictionary,
    engine: &'a SVStratificationEngine,
    limits: &Thresholds,
    matched: &mut Vec<&'a str>,
    split: bool,
    allowMultiple: bool,
) -> HtsResult<Value> {
    let record = create(vc, master)?;
    engine.getMatches(&record, limits, matched)?;
    if matched.is_empty() {
        return Ok(Value::from(DEFAULT_STRATUM));
    }
    // STRAT is sorted by the JDK String order. Writers still receive
    // records in stratum insertion order, including partial failures.
    let mut names;
    let ordered = if matched.len() > 1 {
        names = matched.clone();
        names.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        &names
    } else {
        &*matched
    };
    if split && !allowMultiple && matched.len() > 1 {
        return Err(gatk(format!("Record {} matched multiple groups: {}. Bypass this error using the --allow-multiple-matches argument",vc.getID(),ordered.join(", "))));
    }
    Ok(Value::List(
        ordered.iter().map(|&name| Value::from(name)).collect(),
    ))
}

fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let limits = Thresholds::new(args)?;
    let master =
        getMasterSequenceDictionary(args.get("sequence-dictionary").ok_or_else(|| {
            argument("Reference dictionary is required; please specify with --sequence-dictionary")
        })?)?;
    let mut walker = MultiVariantWalker::new(args, &master)?;
    let engine = loadStratificationConfig(args, &master)?;
    let split = enabled(args, SPLIT, false);
    let multiple = enabled(args, MULTIPLE, false);
    let mut header = VCFHeader::copy(walker.getHeaderForVariants());
    addStratifyMetadata(&mut header)?;
    let mut writers = Writers::new();
    let mut matched = Vec::new();
    let status = initializeWriters(
        &mut writers,
        args,
        &header,
        walker.getBestAvailableSequenceDictionary(),
        &engine,
        split,
    )
    .and_then(|()| {
        walker.traverse(|vc| {
            let value = annotate(
                &vc,
                &master,
                &engine,
                &limits,
                &mut matched,
                split,
                multiple,
            )
            .map_err(|cause| {
                let mut description = Builder::fromVariant(&vc);
                if args.values("variant").len() == 1 {
                    description.source(args.get("variant"));
                }
                let text = description
                    .makeOwned()
                    .and_then(|v| v.toString())
                    .unwrap_or_else(|_| vc.toStringWithoutGenotypes());
                let mut error = gatk(format!(
                    "Exception thrown at {}:{} {text}",
                    vc.getContig(),
                    vc.getStart()
                ));
                error.1.push_str("\nCaused by: ");
                error.1.push_str(&cause.1);
                error
            })?;
            let mut b = Builder::fromOwnedVariant(vc);
            b.attribute(STRATUM_INFO_KEY, value);
            let out = b.makeOwned().map_err(internal)?;
            let mut emit = |name: &str, v: VC| {
                writers
                    .get_mut(name)
                    .ok_or_else(|| gatk(format!("Writer not found for group: {name}")))?
                    .add(v)
                    .map_err(writerError)
            };
            if split {
                if let Some((last, previous)) = matched.split_last() {
                    for name in previous {
                        emit(name, out.clone())?;
                    }
                    return emit(last, out);
                }
            }
            emit(DEFAULT_STRATUM, out)
        })
    });
    let mut closed = Ok(());
    for writer in writers.values_mut() {
        closed = closed.and(writer.close().map_err(internal));
    }
    status.and(closed).and(walker.close())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut specs = OPTIONS.to_vec();
    specs.extend(crate::required_sv_stratification_arguments::arguments());
    run_cli(args, &specs, execute)
}
