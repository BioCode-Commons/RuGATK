//! ExampleMultiFeatureWalker.java. Preserve both the printed order and the
//! example's list of the actual features it visited.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::withVerbosity,
    failure::{Failure, HtsResult},
    feature_input::native::FeatureInput,
    gatk_annotation_plugin_native::warning,
    main_program::ToolUsage,
    multi_feature_walker::variants::{VariantFeatures, WalkedFeature},
    queryname_sam::{withCommandLineStartup, withParsedArguments},
    read_walker_native::sam::{resolveReadFiltersWithStringency, sam_specs},
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

const USAGE: ToolUsage = ToolUsage::ExampleMultiFeatureWalker;

pub struct ExampleMultiFeatureWalker<F = VariantContext> {
    features: Vec<F>,
}

impl<F> Default for ExampleMultiFeatureWalker<F> {
    fn default() -> Self {
        Self {
            features: Vec::new(),
        }
    }
}

pub trait PrintableFeature {
    fn print(&self, out: &mut impl Write) -> HtsResult<()>;
}

impl PrintableFeature for VariantContext {
    fn print(&self, out: &mut impl Write) -> HtsResult<()> {
        writeln!(out, "{}", self.toString().map_err(user)?).map_err(user)
    }
}

impl PrintableFeature for WalkedFeature {
    fn print(&self, out: &mut impl Write) -> HtsResult<()> {
        match self {
            Self::Variant(v) => v.print(out),
            Self::Bed(_, label) => writeln!(out, "{label}").map_err(user),
            Self::Interval(i) => writeln!(out, "{i}").map_err(user),
        }
    }
}

impl<F: PrintableFeature> ExampleMultiFeatureWalker<F> {
    pub fn features(&self) -> &[F] {
        &self.features
    }

    pub fn apply(&mut self, feature: F, out: &mut impl Write) -> HtsResult<()> {
        self.features.push(feature);
        let current = self.features.last().expect("just appended a feature");
        current.print(out)
    }
}

impl ExampleMultiFeatureWalker<WalkedFeature> {
    fn run<'a>(
        args: &'a ParsedArguments<'_>,
        inputs: Vec<FeatureInput<'a>>,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<()> {
        let mut sources = VariantFeatures::onStartup(args, inputs, USAGE, temp)?;
        let mut walker = Self::default();
        let mut out = BufWriter::new(io::stdout().lock());
        let traversal = sources.traverse(|feature| walker.apply(feature, &mut out));
        let flush = out.flush().map_err(user);
        let close = sources.close();
        traversal.and(flush).and(close)
    }
}

fn bind<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<Vec<FeatureInput<'a>>> {
    // Bind each expanded path before the first untagged clear, without opening it.
    let cleared = args.clearedGroups("feature").next();
    let (values, tags) = cleared.unwrap_or_else(|| (args.values("feature"), args.tags("feature")));
    let mut inputs = Vec::with_capacity(values.len());
    for (raw, tag) in values.iter().zip(tags) {
        let input = FeatureInput::from_argument(raw, tag.as_deref()).map_err(|_| {
            USAGE.print_parse_error_usage();
            Failure(1, format!(
                "Argument feature has a bad value: {raw}. Failure constructing 'FeatureInput' from the string '{raw}'."
            ))
        })?;
        inputs.push(input);
    }
    // A later clear cannot issue a second warning on a required collection.
    for message in &args.warnings {
        if message.ends_with(": F/feature.") {
            if args.originalCommandLineValues("feature").next() != Some("null") {
                warning("NamedArgumentDefinition", format_args!("{message}"));
            }
            break;
        }
        warning("NamedArgumentDefinition", format_args!("{message}"));
    }
    if cleared.is_some() {
        USAGE.print_parse_error_usage();
        return Err(Failure(
            1,
            "Non \"null\" value must be provided for 'F/feature'".into(),
        ));
    }
    // A nullable validation stringency is only dereferenced when a read
    // source actually opens. A feature-only invocation may leave it null.
    let validate = || {
        resolveReadFiltersWithStringency(
            args,
            &["WellformedReadFilter"],
            0,
            None,
            args.get("read-validation-stringency")
                .filter(|v| *v != "null"),
            false,
        )?
        .predicates(args)
        .map(|_| ())
    };
    match args.get("verbosity") {
        Some("null") => validate(),
        value => withVerbosity(value, validate),
    }
    .inspect_err(|_| USAGE.print_parse_error_usage())?;
    if inputs.is_empty() {
        let error = Failure(
            1,
            "Argument feature was missing: Argument 'feature' is required".into(),
        );
        USAGE.print_read_interval_error_usage(args, &error);
        return Err(error);
    }
    Ok(inputs)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut specs = sam_specs(false, &[]);
    specs.retain(|s| s.name != "output");
    for spec in &mut specs {
        match spec.name {
            "input" => {
                spec.required = false;
                spec.taggable = true;
            }
            "read-index" | "reference" | "tmp-dir" => spec.taggable = true,
            _ => {}
        }
    }
    specs.extend([
        Spec::new("feature", "F", false, true).taggable(),
        Spec::new("sequence-dictionary", "", false, false).taggable(),
        Spec::new("gatk-config-file", "", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new("seconds-between-progress-updates", "", false, false),
        Spec::new("lenient", "LE", true, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("sites-only-vcf-output", "", true, false),
    ]);
    report(withParsedArguments(args, &specs, Some(USAGE), |parsed| {
        let inputs = bind(parsed)?;
        withCommandLineStartup(parsed, crate::gkl_bgzf::Level::Writer, Some(USAGE), |temp| {
            if parsed.get("verbosity") == Some("null") {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            withVerbosity(parsed.get("verbosity"), || {
                ExampleMultiFeatureWalker::run(parsed, inputs, temp)
            })
        })
    }))
}
