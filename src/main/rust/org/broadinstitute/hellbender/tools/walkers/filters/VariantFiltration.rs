//! VariantFiltration.java, using the numeric and read-only record JEXL profiles.
#![allow(non_snake_case)]
use crate::{
    allele_filter_utils_native::addAlleleAndSiteFilters,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::AS_FILTER_STATUS_KEY,
    feature_data_source_native::{bed_track, variant_track::FeatureDataSource},
    gatk_variant_context_utils_native::{addChromosomeCountsToHeader, applyGenotypeFilters, setFilteredGenotypeToNocall, trimAlleles},
    queryname_sam::exception,
    read_walker_native::library::RecordExpression,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli_with_usage, writerError, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        ExpressionError, Genotype, JexlMissingValueTreatment, JexlVCMatchExp, VariantContext,
        VariantContextBuilder, VariantContextUtils,
    },
    vcf::{
        VCFFilterHeaderLine, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine,
        VCFReader, VCFStandardHeaderLines,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const CLUSTERED_SNP_FILTER_NAME: &str = "SnpCluster";
const OPTIONS: &[Spec<'static>] = &[
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
    Spec::new("mask", "mask", false, false).taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("filter-expression", "filter", false, true),
    Spec::new("filter-name", "", false, true),
    Spec::new("genotype-filter-expression", "G-filter", false, true),
    Spec::new("genotype-filter-name", "G-filter-name", false, true),
    Spec::new("cluster-size", "cluster", false, false),
    Spec::new("cluster-window-size", "window", false, false),
    Spec::new("mask-extension", "", false, false),
    Spec::new("mask-name", "", false, false),
    Spec::new("filter-not-in-mask", "", true, false),
    Spec::new("missing-values-evaluate-as-failing", "", true, false),
    Spec::new("invalidate-previous-filters", "", true, false),
    Spec::new("invert-filter-expression", "invfilter", true, false),
    Spec::new("invert-genotype-filter-expression", "invG-filter", true, false),
    Spec::new("set-filtered-genotype-to-no-call", "", true, false),
    Spec::new("apply-allele-specific-filters", "", true, false),
    Spec::new("mask-description", "", false, false),
];

const HEADER_OPTIONS: &[(&str, Option<&str>)] = &[
    ("mask", None), ("output", None), ("filter-expression", None), ("filter-name", None),
    ("genotype-filter-expression", None), ("genotype-filter-name", None),
    ("cluster-size", Some("3")), ("cluster-window-size", Some("0")),
    ("mask-extension", Some("0")), ("mask-name", Some("Mask")),
    ("filter-not-in-mask", Some("false")), ("missing-values-evaluate-as-failing", Some("false")),
    ("invalidate-previous-filters", Some("false")), ("invert-filter-expression", Some("false")),
    ("invert-genotype-filter-expression", Some("false")),
    ("set-filtered-genotype-to-no-call", Some("false")),
    ("apply-allele-specific-filters", Some("false")), ("mask-description", None),
];

pub(crate) enum Predicate<'a> {
    Numeric(JexlVCMatchExp),
    Record(RecordExpression<'a>),
}

pub(crate) struct FilterExpression<'a> {
    name: String,
    source: &'a str,
    pub(crate) predicate: Predicate<'a>,
}

impl<'a> FilterExpression<'a> {
    fn name(&self) -> &str { &self.name }
    fn source(&self) -> &str { self.source }

    pub(crate) fn compile(names: &[String], expressions: &'a [String], sample: bool) -> HtsResult<Vec<Self>> {
        if names.len() != expressions.len() {
            return Err(expressionError(ExpressionError::LengthMismatch {
                names: names.to_vec(),
                expressions: expressions.to_vec(),
            }));
        }
        // HTSJDK's list overload puts the arguments in a Java HashMap first.
        // A repeated key keeps its place but takes the last expression.
        let mut ordered = rupicard_jdk::java::util::hash_map::StringValueMap::default();
        for (name, source) in names.iter().zip(expressions) {
            ordered.put(Some(JStr::from(name.as_str())), (name, source));
        }
        let mut compiled = Vec::with_capacity(names.len());
        for (name, source) in ordered.values().copied() {
            let keys = std::slice::from_ref(name);
            let sources = std::slice::from_ref(source);
            let numeric = if sample {
                VariantContextUtils::initializeMatchExpsFromLists(keys, sources)
                    .map_err(expressionError)
            } else {
                initializeSiteExpressions(keys, sources)
            };
            let predicate = match numeric {
                Ok(mut list) => Predicate::Numeric(list.remove(0)),
                Err(e) if e.0 == 69 || source.contains("##") || source.contains("//") => {
                    let expr = RecordExpression::compile(source).map_err(|err| {
                        if err.0 == 3 {
                            exception("java.lang.IllegalArgumentException", format!(
                                "Argument {name}has a bad value. Invalid expression used ({source}). Please see the JEXL docs for correct syntax."
                            ))
                        } else { err }
                    })?;
                    Predicate::Record(expr)
                }
                Err(error) => return Err(error),
            };
            compiled.push(Self { name: name.clone(), source, predicate });
        }
        Ok(compiled)
    }
}

struct VariantFiltration<'a> {
    filterExps: Vec<FilterExpression<'a>>,
    genotypeFilterExps: Vec<FilterExpression<'a>>,
    howToTreatMissingValues: JexlMissingValueTreatment,
    invertFilterExpression: bool,
    invertGenotypeFilterExpression: bool,
    invalidatePreviousFilters: bool,
    setFilteredGenotypesToNocall: bool,
    applyForAllele: bool,
    filterRecordsNotInMask: bool,
    maskName: String,
    maskExtension: i32,
    mask: Option<FeatureDataSource>,
    bed: Option<bed_track::FeatureDataSource>,
    clusterSize: usize,
    clusterWindow: i32,
    driving: Option<FeatureDataSource>,
    snpsInVicinity: Vec<i32>,
}

fn integer(args: &ParsedArguments<'_>, name: &str, default: i32) -> HtsResult<i32> {
    match args.get(name) {
        None => Ok(default),
        Some(s) => parseInt(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {name} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'."
        ))),
    }
}

/// Keep site predicates and their numeric conversion identical for
/// VariantFiltration and VariantEval. Compile once before traversal.
pub(crate) fn initializeSiteExpressions(
    names: &[String],
    expressions: &[String],
) -> HtsResult<Vec<JexlVCMatchExp>> {
    VariantContextUtils::initializeMatchExpsWithNumericInfo(
        names, expressions,
        // Upper-case identifiers can name INFO annotations or filters.
        // Never treat a built-in JEXL variable as a missing annotation.
        |key| key.as_bytes()[0].is_ascii_uppercase()
            && !matches!(key, "CHROM" | "TYPE" | "ALLELES" | "FILTER"),
        parseNumericInfo,
    ).map_err(|error| {
        if let ExpressionError::UnsupportedExpression { name, .. } = &error {
            let source = names.iter().zip(expressions)
                .rev().find(|(id, _)| *id == name).map(|(_, text)| text.as_str());
            if let Some(text) = source {
                // A comparison with no right operand is invalid JEXL.
                // Distinguish this error from unimplemented syntax.
                if text.trim_end().ends_with(['<', '>', '=']) {
                    return exception("java.lang.IllegalArgumentException", format!(
                        "Argument {name}has a bad value. Invalid expression used ({text}). Please see the JEXL docs for correct syntax."
                    ));
                }
            }
        }
        expressionError(error)
    })
}

pub(crate) fn expressionError(error: ExpressionError) -> Failure {
    match error {
        ExpressionError::LengthMismatch { .. } | ExpressionError::InvalidArgument(_) =>
            exception("java.lang.IllegalArgumentException", error),
        ExpressionError::NumberFormat(message) =>
            exception("java.lang.NumberFormatException", message),
        _ => Failure(69, error.to_string()),
    }
}

fn parseNumericInfo(text: &str, decimal: bool) -> Result<f64, ExpressionError> {
    let value = JStr::from(text);
    // A decimal on the right of a JEXL comparison selects floating-point
    // conversion. An integer literal does not coerce "15.83" to a double.
    if decimal {
        let n = rupicard_jdk::java::lang::double::parseDouble(&value)
            .map_err(|e| ExpressionError::NumberFormat(e.to_string()))?;
        if n.is_finite() { Ok(n) }
        else { Err(ExpressionError::UnsupportedValue { field: "INFO" }) }
    } else if let Ok(n) = parseInt(&value) {
        Ok(f64::from(n))
    } else if text.contains('.') {
        Err(ExpressionError::NumberFormat(format!("For input string: \"{text}\"")))
    } else {
        Err(ExpressionError::UnsupportedValue { field: "INFO" })
    }
}

impl<'a> VariantFiltration<'a> {
    fn onTraversalStart(
        args: &'a ParsedArguments<'_>, mask: Option<FeatureDataSource>,
        bed: Option<bed_track::FeatureDataSource>,
    ) -> HtsResult<Self> {
        let clusterSize = integer(args, "cluster-size", 3)?;
        let clusterWindow = integer(args, "cluster-window-size", 0)?;
        let maskExtension = integer(args, "mask-extension", 0)?;
        let filterRecordsNotInMask = enabled(args, "filter-not-in-mask", false);
        let bad = |name: &str, message: &str| Failure(1,
            format!("Argument {name} has a bad value: {message}"));
        if clusterSize <= 1 {
            return Err(bad("cluster-size", "values lower than 2 are not allowed"));
        }
        if maskExtension < 0 {
            return Err(bad("mask-extension", "negative values are not allowed"));
        }
        if mask.is_none() && bed.is_none() {
            for name in ["filter-not-in-mask", "mask-description"] {
                if (name == "filter-not-in-mask" && filterRecordsNotInMask)
                    || (name == "mask-description" && args.has(name))
                {
                    return Err(bad(name, "argument not allowed if mask argument is not provided"));
                }
            }
        }
        let filterExps = FilterExpression::compile(
            args.values("filter-name"), args.values("filter-expression"), false,
        )?;
        let genotypeFilterExps = FilterExpression::compile(
            args.values("genotype-filter-name"), args.values("genotype-filter-expression"), true,
        )?;
        let driving = if clusterWindow > 0 {
            Some(FeatureDataSource::new(args.get("variant").unwrap(),
                args.tags("variant").first().and_then(Option::as_deref))?)
        } else { None };
        Ok(Self {
            filterExps, genotypeFilterExps, filterRecordsNotInMask, mask, bed, maskExtension,
            clusterWindow, clusterSize: clusterSize as usize, driving, snpsInVicinity: Vec::new(),
            applyForAllele: enabled(args, "apply-allele-specific-filters", false),
            maskName: args.get("mask-name").unwrap_or("Mask").to_owned(),
            invertFilterExpression: enabled(args, "invert-filter-expression", false),
            invertGenotypeFilterExpression: enabled(args, "invert-genotype-filter-expression", false),
            setFilteredGenotypesToNocall: enabled(args, "set-filtered-genotype-to-no-call", false),
            invalidatePreviousFilters: enabled(args, "invalidate-previous-filters", false),
            howToTreatMissingValues: if enabled(args, "missing-values-evaluate-as-failing", false) {
                JexlMissingValueTreatment::TREAT_AS_MATCH
            } else { JexlMissingValueTreatment::TREAT_AS_MISMATCH },
        })
    }

    fn possiblyInvertFilterExpression(&self, description: &str) -> String {
        if self.invertFilterExpression { format!("Inverse of: {description}") }
        else { description.to_owned() }
    }

    fn initializeVcfWriter(
        &self, input: &VCFHeader, args: &ParsedArguments<'_>,
    ) -> HtsResult<VCFHeader> {
        let mut lines = input.getMetaDataInInputOrder();
        if self.applyForAllele {
            lines.push(VCFInfoHeaderLine::new(
                AS_FILTER_STATUS_KEY, VCFHeaderLineCount::A, VCFHeaderLineType::String,
                "Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles.",
            ).map_err(internal)?.into());
        }
        if self.setFilteredGenotypesToNocall {
            addChromosomeCountsToHeader(&mut lines)?;
        }
        if self.clusterWindow > 0 {
            lines.push(VCFFilterHeaderLine::new(CLUSTERED_SNP_FILTER_NAME, "SNPs found in clusters")
                .map_err(internal)?.into());
        }
        if !self.genotypeFilterExps.is_empty() {
            lines.push(VCFStandardHeaderLines::getFormatLine("FT").map_err(internal)?.clone().into());
        }
        // Java applies the site inversion flag to both descriptions.
        for exp in self.filterExps.iter().chain(&self.genotypeFilterExps) {
            lines.push(VCFFilterHeaderLine::new(
                exp.name(), &self.possiblyInvertFilterExpression(exp.source()),
            ).map_err(user)?.into());
        }
        if self.mask.is_some() || self.bed.is_some() {
            let description = args.get("mask-description").unwrap_or(
                if self.filterRecordsNotInMask { "Doesn't overlap a user-input mask" }
                else { "Overlaps a user-input mask" });
            lines.push(VCFFilterHeaderLine::new(&self.maskName, description).map_err(user)?.into());
        }
        getDefaultToolVCFHeaderLines(&mut lines, args, "VariantFiltration", HEADER_OPTIONS)?;
        VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
            .map_err(internal)
    }

    fn apply(&mut self, variant: VariantContext) -> HtsResult<VariantContext> {
        if !self.applyForAllele { return self.filter(variant); }
        let split = Self::splitMultiAllelics(&variant)?;
        let mut filters = Vec::with_capacity(split.len());
        for sub in split {
            filters.push(self.filter(sub)?.filtersInIterationOrder().to_vec());
        }
        addAlleleAndSiteFilters(variant, &filters, self.invalidatePreviousFilters)
    }

    fn splitMultiAllelics(vc: &VariantContext) -> HtsResult<Vec<VariantContext>> {
        // SimpleSplit does not copy INFO, FORMAT, ID, quality or filters.
        // Each alternate gets its own trimmed interval for feature queries.
        let mut results = Vec::with_capacity(vc.getAlternateAlleles().len());
        for allele in vc.getAlternateAlleles() {
            let mut builder = VariantContextBuilder::new();
            builder.source("SimpleSplit").chr(vc.getContig())
                .start(i64::from(vc.getStart())).stop(i64::from(vc.getEnd()))
                .alleles([vc.getReference().clone(), allele.clone()]);
            results.push(trimAlleles(builder.makeOwned().map_err(internal)?, true, true)?);
        }
        Ok(results)
    }

    fn matchesFilter(
        &self,
        vc: &VariantContext,
        genotype: Option<&Genotype>,
        exp: &FilterExpression<'_>,
        invert: bool,
    ) -> HtsResult<bool> {
        let matched = match &exp.predicate {
            Predicate::Numeric(numeric) =>
                VariantContextUtils::matchRecord(vc, genotype, numeric, self.howToTreatMissingValues)
                    .map_err(expressionError)?,
            Predicate::Record(expr) => match expr.evaluate(vc, genotype)? {
                Some(value) => value,
                None => self.howToTreatMissingValues.getMissingValueOrExplode()
                    .map_err(expressionError)?,
            },
        };
        Ok(matched != invert)
    }

    fn getGenotypeFilters(&self, vc: &VariantContext, g: &Genotype) -> HtsResult<Vec<String>> {
        let mut filters = Vec::new();
        if let Some(ft) = g.getFilters() {
            filters.extend(ft.trim_end_matches(';').split(';').map(str::to_owned));
        }
        for exp in &self.genotypeFilterExps {
            if self.matchesFilter(vc, Some(g), exp, self.invertGenotypeFilterExpression)? {
                filters.push(exp.name().to_owned());
            }
        }
        Ok(filters)
    }

    fn addMaskIfCoversVariant(&mut self, vc: &VariantContext, filters: &mut Vec<String>)
        -> HtsResult<()>
    {
        if filters.contains(&self.maskName) { return Ok(()); }
        let start = (vc.getStart() - self.maskExtension).max(1);
        let end = vc.getEnd().saturating_add(self.maskExtension);
        let hasValues = if let Some(mask) = &mut self.mask {
            mask.getValues(vc.getContig(), start, end, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)?
                .next().is_some()
        } else if let Some(bed) = &mut self.bed {
            bed.hasValues(vc.getContig(), start, end, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)?
        } else { return Ok(()) };
        if hasValues != self.filterRecordsNotInMask {
            filters.push(self.maskName.clone());
        }
        Ok(())
    }

    fn areClusteredSNPs(&mut self, current: &VariantContext) -> HtsResult<bool> {
        let Some(driving) = &mut self.driving else { return Ok(false) };
        if !current.isSNP() { return Ok(false); }
        let snps = &mut self.snpsInVicinity;
        snps.clear();
        let start = current.getStart();
        let vicinity = driving.getValues(
            current.getContig(), (start - self.clusterWindow).max(1),
            current.getEnd().saturating_add(self.clusterWindow), DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
        )?;
        snps.extend(vicinity.filter(|v| v.isSNP()).map(|v| v.getStart()));
        snps.sort_unstable();
        // The upstream test is strict and only requires the first SNP
        // to be at or before the current position.
        Ok(snps.windows(self.clusterSize)
            .take_while(|w| w[0] <= start)
            .any(|w| w[self.clusterSize - 1] - w[0] < self.clusterWindow))
    }

    fn filter(&mut self, vc: VariantContext) -> HtsResult<VariantContext> {
        let mut filters = if self.invalidatePreviousFilters { Vec::new() }
            else { vc.filtersInIterationOrder().to_vec() };
        self.addMaskIfCoversVariant(&vc, &mut filters)?;
        // JEXL also resolves DP and GQ from matching filter labels when
        // the INFO field is absent. It must see the reset or masked site.
        let vc = if filters != vc.filtersInIterationOrder() {
            let mut updated = VariantContextBuilder::fromVariant(&vc);
            if filters.is_empty() { updated.unfiltered(); }
            else { updated.filters(&filters); }
            updated.makeOwned().map_err(internal)?
        } else { vc };
        let mut recount = None;
        let genotypes = if self.setFilteredGenotypesToNocall {
            let mut builder = VariantContextBuilder::fromVariant(&vc);
            setFilteredGenotypeToNocall(&mut builder, &vc, true,
                |vc, g| self.getGenotypeFilters(vc, g))?;
            recount = Some(builder);
            None
        } else if !self.genotypeFilterExps.is_empty() {
            let (updated, _) = applyGenotypeFilters(
                &vc, false, |vc, g| self.getGenotypeFilters(vc, g),
            )?;
            Some(updated)
        } else { None };
        if self.areClusteredSNPs(&vc)? && !filters.iter().any(|s| s == CLUSTERED_SNP_FILTER_NAME) {
            filters.push(CLUSTERED_SNP_FILTER_NAME.to_owned());
        }
        for exp in &self.filterExps {
            if self.matchesFilter(&vc, None, exp, self.invertFilterExpression)?
                && !filters.iter().any(|s| s == exp.name())
            {
                filters.push(exp.name().to_owned());
            }
        }
        let Some(mut builder) = recount else {
            let applied = !filters.is_empty() || !self.invalidatePreviousFilters;
            return vc.withFiltersOwned(applied.then_some(filters), genotypes).map_err(internal);
        };
        if !filters.is_empty() {
            builder.filters(filters);
        } else if self.invalidatePreviousFilters {
            builder.unfiltered();
        } else {
            builder.passFilters();
        }
        builder.makeOwned().map_err(internal)
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut resources = Vec::new();
    let mut bed = None;
    if let Some(raw) = args.get("mask") {
        let tag = args.tags("mask").first().and_then(Option::as_deref);
        if raw.ends_with(".bed") || raw.ends_with(".bed.gz") {
            bed = Some(bed_track::FeatureDataSource::new(raw, tag)?);
        } else {
            resources.push(FeatureDataSource::new(raw, tag)?);
        }
    }
    let mut source = VariantWalkerBase::new(args, &mut resources)?;
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        if let Some(b) = &bed { b.validate(source.getBestAvailableSequenceDictionary())?; }
    }
    let mut tool = VariantFiltration::onTraversalStart(args, resources.pop(), bed)?;
    let mut writer = source.createVCFWriter(args)?;
    let status = tool.initializeVcfWriter(source.getHeaderForVariants(), args).and_then(|header| {
        writer.writeHeader(&header).map_err(internal)?;
        source.traverse(|vc| writer.add(tool.apply(vc)?).map_err(writerError))
    });
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    if let Some(mut b) = tool.bed { b.close()?; }
    for extra in [tool.mask, tool.driving].into_iter().flatten() {
        let mut reader = extra.reader;
        reader.close().map_err(user)?;
    }
    source.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_usage("VariantFiltration", args, OPTIONS, execute)
}
