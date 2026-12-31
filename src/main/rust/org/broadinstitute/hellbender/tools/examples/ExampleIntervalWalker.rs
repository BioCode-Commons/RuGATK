//! Shared interval and feature context output for the two hidden examples.
use crate::{
    example_feature_walker::ExampleFeatureWalker,
    example_variant_walker::{check_variant, VariantArguments},
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_input::FeatureInput,
    feature_walker::FeatureWalker,
    gatk_annotation_plugin_native::warning,
    gatk_path::GATKPath,
    gatk_tool_native::{load_master_for_reads, InputHeaders},
    interval_walker::IntervalWalker,
    logging_utils::{bindVerbosity, withBoundVerbosity},
    main_program::ToolUsage,
    optional_variant_input_argument_collection as variants,
    queryname_sam::{self as cli, scalarGATKPath},
    read_input_argument_collection::BoundReadPaths,
    read_walker_native::{
        read_filter::ReadFilter,
        sam::{self, ReadToolOptions},
        Predicate, ReadsPathDataSource,
    },
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{samtools::QueryInterval, variant::vcf::VCFReader};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, BufWriter, Write},
    path::Path,
    process::ExitCode,
};

pub(crate) fn run_os(tool: &str, args: &[impl AsRef<OsStr>]) -> Option<ExitCode> {
    let usage = match tool {
        "ExampleIntervalWalker" => ToolUsage::ExampleIntervalWalker,
        "ExampleFeatureWalker" => ToolUsage::ExampleFeatureWalker,
        "ExampleVariantWalker" => ToolUsage::ExampleVariantWalker,
        "ExampleTwoPassVariantWalker" => ToolUsage::ExampleTwoPassVariantWalker,
        _ => return None,
    };
    let feature = matches!(usage, ToolUsage::ExampleFeatureWalker);
    let mut specs = sam::sam_specs(false, ReadToolOptions::ARGUMENTS);
    for s in &mut specs {
        ReadToolOptions::preserve_flag_alias(s);
        match s.name {
            "input" | "output" => {
                s.required = false;
                s.taggable = true;
            }
            "read-index" | "reference" | "tmp-dir" => s.taggable = true,
            "intervals" => s.required = matches!(usage, ToolUsage::ExampleIntervalWalker),
            _ => {}
        }
    }
    if feature {
        specs.extend([
            Spec::new("feature_file", "F", false, false).taggable(),
            Spec::new("auxiliaryVariants", "av", false, false).taggable(),
        ]);
    } else if matches!(usage, ToolUsage::ExampleIntervalWalker) {
        specs.push(variants::ARGUMENT);
    } else {
        VariantArguments::specs(&mut specs, usage);
    }
    Some(report(cli::withParsedArguments(
        args,
        &specs,
        Some(usage),
        |a| {
            for msg in &a.warnings {
                warning("NamedArgumentDefinition", format_args!("{msg}"));
            }
            let level = bindVerbosity(a.get("verbosity"))
                .inspect_err(|_| usage.print_parse_error_usage())?;
            let bound = ExampleIntervalWalker::bind(a, usage)
                .inspect_err(|e| ReadToolOptions::binding_error(a, usage, e))?;
            withBoundVerbosity(level, || {
                cli::withCommandLineStartup(
                    a,
                    crate::gkl_bgzf::Level::Writer,
                    Some(usage),
                    |temp| bound.execute(a, usage, temp),
                )
            })
        },
    )))
}

struct ExampleIntervalWalker<'a> {
    variant: Option<VariantArguments<'a>>,
    inputs: Vec<FeatureInput<'a>>,
    driving: Option<GATKPath<'a>>,
    output: Option<GATKPath<'a>>,
    reference: Option<GATKPath<'a>>,
    retries: i32,
    seconds: f64,
    read_paths: BoundReadPaths<'a>,
    filters: Vec<Predicate<'a>>,
}
impl<'a> ExampleIntervalWalker<'a> {
    fn bind(a: &'a ParsedArguments<'_>, usage: ToolUsage) -> HtsResult<Self> {
        let feature = matches!(usage, ToolUsage::ExampleFeatureWalker);
        let auxiliary = !matches!(usage, ToolUsage::ExampleIntervalWalker);
        let inputs = variant_inputs(a, auxiliary)?;
        let driving = GATKPath::fromArguments(a, "feature_file")?;
        let output = GATKPath::fromArguments(a, "output")?;
        let reference = GATKPath::fromArguments(a, "reference")?;
        for key in ["input", "read-index"] {
            crate::gatk_path::validateClearedPaths(a, key, None)?;
        }
        let read_paths = BoundReadPaths::bind(a)?;
        ReadToolOptions::validate_shard_limit(a)?;
        let (retries, seconds) = ReadToolOptions::parse_numeric(a)?;
        let intervals = crate::required_interval_argument_collection::ReadIntervalOptions::bind(a)?;
        let filters = sam::resolveReadFiltersWithStringency(
            a,
            &["WellformedReadFilter"],
            0,
            None,
            a.get("read-validation-stringency").filter(|v| *v != "null"),
            true,
        )?
        .predicates(a)?;
        if feature && !a.has("feature_file") {
            return Err(Failure(
                1,
                "Argument feature_file was missing: Argument 'feature_file' is required".into(),
            ));
        }
        let variant = VariantArguments::bind(a, usage, intervals)?;
        Ok(Self {
            variant,
            read_paths,
            inputs,
            driving,
            output,
            reference,
            retries,
            seconds,
            filters,
        })
    }

    fn execute(
        self,
        a: &ParsedArguments<'_>,
        usage: ToolUsage,
        temp: Option<&Path>,
    ) -> HtsResult<()> {
        let Self {
            variant,
            read_paths,
            inputs,
            driving,
            output,
            reference,
            retries,
            seconds,
            mut filters,
        } = self;
        let feature = matches!(usage, ToolUsage::ExampleFeatureWalker);
        if retries < 0 {
            return Err(cli::exception(
                "java.lang.IllegalArgumentException",
                "maxRetries must be >= 0",
            ));
        }
        let master = load_master_for_reads(a)?;
        let path = reference.as_ref().map(GATKPath::toPath).transpose()?;
        let reference = path.map(ReferenceContext::new).transpose()?;
        let mut reads = (!read_paths.sources.is_empty())
            .then(|| ReadsPathDataSource::openBound(a, path, true, read_paths))
            .transpose()?;
        let header = reads.as_ref().map(ReadsPathDataSource::getSharedHeader);
        let read_dict = header.as_ref().map(|h| h.getSequenceDictionary());
        let ref_dict = reference
            .as_ref()
            .map(ReferenceContext::getSequenceDictionary)
            .transpose()?;
        let primary = master.as_ref().or(ref_dict).or(read_dict);
        let mut tracks = Vec::new();
        let mut dictionaries = Vec::new();
        let mut unindexed = None;
        for (i, input) in inputs.iter().enumerate() {
            check_variant(input.asHtsPath(), temp)?;
            let raw = input.getFeaturePath();
            let mut track = FeatureDataSource::new(raw, input.getTag())?;
            if !inputs[..i].contains(input) {
                dictionaries.extend(track.getSequenceDictionary()?);
            }
            if !track.reader.isQueryable().map_err(user)? {
                unindexed.get_or_insert(raw);
            }
            tracks.push(track);
        }
        if feature && driving.is_none() {
            return Err(cli::exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "drivingPath" is null"#,
            ));
        }
        let driver = variant
            .map(|v| {
                v.open(
                    a,
                    &mut tracks,
                    reference.as_ref(),
                    reads.as_ref(),
                    master.as_ref(),
                    temp,
                )
            })
            .transpose()?;
        if matches!(usage, ToolUsage::ExampleTwoPassVariantWalker) {
            let result = driver.expect("bound variant driver").two_pass(
                a,
                output.as_ref(),
                seconds,
                reads.is_some(),
            );
            return result
                .and(reference.map_or(Ok(()), ReferenceContext::close))
                .and(reads.map_or(Ok(()), |mut r| r.close()));
        }
        let mut bed = driving
            .as_ref()
            .map(|f| ExampleFeatureWalker::open(f, temp))
            .transpose()?;
        if let Some(source) = &bed {
            dictionaries.extend(source.dictionary.as_ref().cloned());
        }
        let best = primary.or_else(|| match dictionaries.as_slice() {
            [d] => Some(d),
            _ => None,
        });
        let bounded =
            !a.values("intervals").is_empty() || !a.values("exclude-intervals").is_empty();
        let ranges = if bounded && driver.is_none() {
            FeatureWalker::resolveFeatureIntervalsWithWarnings(a, best, true, "", true)
                .inspect_err(|e| usage.print_read_interval_error_usage(a, e))?
        } else {
            Vec::new()
        };
        if driver.is_none() && a.get("disable-sequence-dictionary-validation") != Some("true") {
            InputHeaders::validate_feature_headers(
                master.as_ref(),
                ref_dict,
                read_dict,
                reads.as_ref().is_some_and(|r| r.has_cram),
                &dictionaries.iter().collect::<Vec<_>>(),
            )?;
        }
        crate::progress_meter::ProgressMeter::validateSeconds(seconds)?;
        if let Some(b) = &bed {
            b.check_ranges(bounded)?;
        }
        let mut out = BufWriter::new(match output {
            Some(p) => p.getOutputStream()?,
            None => Box::new(io::stdout()),
        });
        // The read source merges multiple BAMs and honors user-configured filters.
        // IntervalWalker owns the reference and variant contexts for both examples.
        let mut walker = IntervalWalker::onStartup(
            None,
            reference,
            tracks.into_iter().map(|t| t.reader).collect(),
        );
        let mut filter = read_dict
            .map(|d| ReadFilter::fromList(&mut filters, d))
            .transpose()?;
        let mut visit = |regions: &[SimpleInterval], current: Option<&str>| {
            walker.traverse(regions,|interval,_,mut reference,mut variants|{
 if let Some(label)=current{writeln!(out,"Current variant: {label}")}else if feature{writeln!(out,"Current feature: htsjdk.tribble.bed.FullBEDFeature:{interval}")}else{writeln!(out,"Current interval: {interval}")}.map_err(user)?;
 if reference.hasBackingDataSource(){writeln!(out,"\tOverlapping reference bases: {}\n",String::from_utf8_lossy(&reference.getBases()?)).map_err(user)?;}
 if let(Some(source),Some(predicate),Some(dict))=(&mut reads,&mut filter,read_dict){
 let q=QueryInterval::new(dict.getSequenceIndex(interval.getContig()),interval.getStart(),interval.getEnd()).map_err(user)?;
 source.setTraversalBounds(std::slice::from_ref(&q),false)?;
 for read in source.iteratorForIntervals(&[q])?{
 let read=read?;
 if predicate.test(&read)?{
 // GATKRead hides SAM coordinates retained on placed unmapped reads.
 let (contig,start,end)=if crate::read_walker_native::mapped(&read){
 (read.getReferenceName(),read.getAlignmentStart(),read.getAlignmentEnd().map_err(cli::sam_error)?)
 }else{
 let unset=crate::read_constants::UNSET_POSITION;
 ("null",unset,unset)
 };
 writeln!(out,"\tOverlapping read at {contig}:{start}-{end}").map_err(user)?;
 }}
 writeln!(out).map_err(user)?;
 }
 // The driving BED is itself a backing feature source, even without -av.
 if feature||current.is_some()||variants.hasBackingDataSource(){
 if let Some(raw)=unindexed{return Err(user(format!("Input {raw} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));}
 for v in variants.getValues()?{
 write_overlap(&mut out,&v,"\t",".")?;
 }
 writeln!(out).map_err(user)?;
 }
 Ok(())
 },|_|Ok(()))
        };
        let result = if let Some(driver) = driver {
            driver.traverse(visit)
        } else {
            match &mut bed {
                Some(b) => b.traverse(&ranges, bounded, |i| visit(std::slice::from_ref(i), None)),
                None => visit(&ranges, None),
            }
        };
        result
            .and(out.flush().map_err(user))
            .and(walker.onShutdown())
            .and(reads.map_or(Ok(()), |mut r| r.close()))
    }
}

pub(crate) fn variant_inputs<'a>(
    a: &'a ParsedArguments<'_>,
    auxiliary: bool,
) -> HtsResult<Vec<FeatureInput<'a>>> {
    let key = if auxiliary {
        "auxiliaryVariants"
    } else {
        "variant"
    };
    let typed = |raw: &str, tag| {
        FeatureInput::from_argument(raw,tag).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {raw}. Failure constructing 'FeatureInput' from the string '{raw}'.")))
    };
    let mut inputs = Vec::new();
    if auxiliary {
        if let Some(raw) = scalarGATKPath(a, key) {
            inputs.push(typed(raw, a.tags(key).first().and_then(Option::as_deref))?);
        }
    } else {
        for (values, tags) in a.clearedGroups(key) {
            for (raw, tag) in values.iter().zip(tags) {
                typed(raw, tag.as_deref())?;
            }
        }
        inputs =
            variants::OptionalVariantInputArgumentCollection::fromParsedArgumentsWith(a, typed)
                .variantFiles
                .unwrap_or_default()
                .into_iter()
                .collect::<HtsResult<_>>()?;
    }

    Ok(inputs)
}
pub(crate) fn write_overlap(
    out: &mut impl Write,
    v: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    prefix: &str,
    separator: &str,
) -> HtsResult<()> {
    let alts = v
        .getAlternateAlleles()
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ");
    writeln!(
        out,
        "{prefix}Overlapping variant at {}:{}-{}{separator} Ref: {} Alt(s): [{alts}]",
        v.getContig(),
        v.getStart(),
        v.getEnd(),
        v.getReference()
    )
    .map_err(user)
}
