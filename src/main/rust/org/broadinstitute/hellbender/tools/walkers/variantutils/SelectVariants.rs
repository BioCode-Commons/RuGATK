//! SelectVariants.java on local indexed VCF and gVCF inputs.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    counting_variant_filter::CountingVariantFilter,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::{setFilteredGenotypeToNocall, trimAlleles},
    genotype_assignment_method::GenotypeAssignmentMethod,
    mendelian_violation::MendelianViolation,
    queryname_sam::exception,
    sample_db::SampleDB,
    variant_filter_library::ALLOW_ALL_VARIANTS,
    variant_filtration::{expressionError, FilterExpression, Predicate},
    variant_ids_variant_filter::VariantIDsVariantFilter,
    variant_types_variant_filter::VariantTypesVariantFilter,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli_with_usage, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, Genotype, GenotypeBuilder, GenotypesContext,
            JexlMissingValueTreatment, VariantAttribute as Value,
            VariantContext as VC, VariantContextBuilder as Builder, VariantContextUtils, VariantType,
        },
        vcf::{
            VCFHeader, VCFHeaderLineCount as Count,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFMetadataLine as Line,
            VCFStandardHeaderLines, VCFUtils,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
    Spec::new("discordance", "disc", false, false).taggable(),
    Spec::new("concordance", "conc", false, false).taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("sample-name", "sn", false, true),
    Spec::new("sample-expressions", "se", false, true),
    Spec::new("exclude-sample-name", "xl-sn", false, true),
    Spec::new("exclude-sample-expressions", "xl-se", false, true),
    Spec::new("select", "", false, true),
    Spec::new("select-genotype-expressions", "select-genotype", false, true),
    Spec::new("apply-jexl-filters-first", "jexl-first", true, false),
    Spec::new("invertSelect", "invert-select", true, false),
    Spec::new("exclude-non-variants", "", true, false),
    Spec::new("exclude-filtered", "", true, false),
    Spec::new("preserve-alleles", "", true, false),
    Spec::new("remove-unused-alternates", "", true, false),
    Spec::new("restrict-alleles-to", "", false, false),
    Spec::new("keep-original-ac", "", true, false),
    Spec::new("keep-original-dp", "", true, false),
    Spec::new("mendelian-violation", "", true, false),
    Spec::new("invert-mendelian-violation", "", true, false),
    Spec::new("mendelian-violation-qual-threshold", "", false, false),
    Spec::new("pedigree", "ped", false, false),
    Spec::new("select-random-fraction", "fraction", false, false),
    Spec::new("remove-fraction-genotypes", "", false, false),
    Spec::new("select-type-to-include", "select-type", false, true),
    Spec::new("select-type-to-exclude", "xl-select-type", false, true),
    Spec::new("ignore-non-ref-in-types", "", true, false),
    Spec::new("keep-ids", "ids", false, true),
    Spec::new("exclude-ids", "xl-ids", false, true),
    Spec::new("fully-decode", "", true, false),
    Spec::new("max-indel-size", "", false, false),
    Spec::new("min-indel-size", "", false, false),
    Spec::new("max-filtered-genotypes", "", false, false),
    Spec::new("min-filtered-genotypes", "", false, false),
    Spec::new("max-fraction-filtered-genotypes", "", false, false),
    Spec::new("min-fraction-filtered-genotypes", "", false, false),
    Spec::new("max-nocall-number", "", false, false),
    Spec::new("max-nocall-fraction", "", false, false),
    Spec::new("set-filtered-gt-to-nocall", "", true, false),
    Spec::new("drop-info-annotation", "DA", false, true),
    Spec::new("drop-genotype-annotation", "DGA", false, true),
    Spec::new("allow-nonoverlapping-command-line-samples", "", true, false),
    Spec::new("suppress-reference-path", "", true, false),
    Spec::new("fail-on-unsorted-genotype", "", true, false),
    Spec::new("genomicsdb-use-bcf-codec", "", true, false),
    Spec::new("call-genotypes", "", true, false),
    Spec::new("genomicsdb-max-alternate-alleles", "", false, false),
];
const DEFAULTS: &[(&str, Option<&str>)] = &[
    ("discordance", None),
    ("concordance", None),
    ("output", None),
    ("sample-name", None),
    ("sample-expressions", None),
    ("exclude-sample-name", None),
    ("exclude-sample-expressions", None),
    ("select", None),
    ("select-genotype-expressions", None),
    ("apply-jexl-filters-first", Some("false")),
    ("invertSelect", Some("false")),
    ("exclude-non-variants", Some("false")),
    ("exclude-filtered", Some("false")),
    ("preserve-alleles", Some("false")),
    ("remove-unused-alternates", Some("false")),
    ("restrict-alleles-to", Some("ALL")),
    ("keep-original-ac", Some("false")),
    ("keep-original-dp", Some("false")),
    ("mendelian-violation", Some("false")),
    ("invert-mendelian-violation", Some("false")),
    ("mendelian-violation-qual-threshold", Some("0.0")),
    ("pedigree", None),
    ("select-random-fraction", Some("1.0")),
    ("remove-fraction-genotypes", Some("0.0")),
    ("select-type-to-include", None),
    ("select-type-to-exclude", None),
    ("ignore-non-ref-in-types", Some("false")),
    ("keep-ids", None),
    ("exclude-ids", None),
    ("fully-decode", Some("false")),
    ("max-indel-size", Some("2147483647")),
    ("min-indel-size", Some("0")),
    ("max-filtered-genotypes", Some("2147483647")),
    ("min-filtered-genotypes", Some("0")),
    ("max-fraction-filtered-genotypes", Some("1.0")),
    ("min-fraction-filtered-genotypes", Some("0.0")),
    ("max-nocall-number", Some("2147483647")),
    ("max-nocall-fraction", Some("1.0")),
    ("set-filtered-gt-to-nocall", Some("false")),
    ("drop-info-annotation", None),
    ("drop-genotype-annotation", None),
    ("allow-nonoverlapping-command-line-samples", Some("false")),
    ("suppress-reference-path", Some("false")),
    ("fail-on-unsorted-genotype", Some("false")),
    ("genomicsdb-max-alternate-alleles", Some("50")),
    ("call-genotypes", Some("false")),
    ("genomicsdb-use-bcf-codec", Some("false")),
    ("genomicsdb-shared-posixfs-optimizations", Some("false")),
    ("genomicsdb-use-gcs-hdfs-connector", Some("false")),
];
fn number(args: &ParsedArguments, key: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(key) else { return Ok(default); };
    double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))
}
fn value(args: &ParsedArguments, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map(|raw| integer(key, raw)).transpose().map(|v| v.unwrap_or(default))
}

fn filterCollectionByExpressions(
    input: &[String],
    expressions: &[String],
) -> HtsResult<Vec<String>> {
    use rupicard_jdk::java::{lang::throwable::JavaException, util::regex::pattern::Pattern};
    if expressions.is_empty() { return Ok(Vec::new()); }
    let invalid = |e: JavaException| {
        exception(e.class, e.message.as_ref().map(|s| s.to_string_lossy()).unwrap_or_default())
    };
    let patterns = expressions.iter().map(|s| Pattern::compile(s).map_err(invalid))
        .collect::<HtsResult<Vec<_>>>()?;
    let mut matched = Vec::new();
    for name in input {
        let mut found = expressions.contains(name);
        for pattern in &patterns {
            if found { break; }
            found = pattern.find(name).map_err(invalid)?;
        }
        if found { matched.push(name.clone()); }
    }
    Ok(matched)
}

fn haveSameGenotypes(a: &Genotype, b: &Genotype, excludeFiltered: bool) -> bool {
    if (a.isCalled() && b.isFiltered()) || (b.isCalled() && a.isFiltered())
        || (excludeFiltered && a.isFiltered() && b.isFiltered()) {
        return false;
    }
    let x = a.getAlleles();
    let y = b.getAlleles();
    x.iter().all(|allele| y.contains(allele)) && y.iter().all(|allele| x.contains(allele))
}

fn sampleHasVariant(g: &Genotype, excludeFiltered: bool) -> bool {
    !g.isHomRef() && (g.isCalled() || (g.isFiltered() && !excludeFiltered))
}

fn compareTrack(
    vc: &VC,
    track: &mut FeatureDataSource,
    samples: &[String],
    noSamplesSpecified: bool,
    excludeFiltered: bool,
    discordant: bool,
) -> HtsResult<bool> {
    let mut matches = track.getValues(vc.getContig(), vc.getStart(), vc.getEnd(), 1000)?;
    if noSamplesSpecified {
        return Ok(matches.next().is_none() == discordant);
    }
    let sites: Vec<_> = matches.collect();
    if !discordant && sites.is_empty() { return Ok(false); }
    for sample in samples {
        let Some(genotype) = vc.getGenotype(sample.as_str()).map_err(internal)? else { continue };
        if discordant && !sampleHasVariant(genotype, excludeFiltered) { continue; }
        let mut found = false;
        for comparison in &sites {
            if let Some(other) = comparison.getGenotype(sample.as_str()).map_err(internal)? {
                if haveSameGenotypes(genotype, other, excludeFiltered) {
                    found = true;
                    break;
                }
            }
        }
        if !found { return Ok(discordant); }
    }
    Ok(!discordant)
}


fn createSampleNameInclusionList(
    args: &ParsedArguments,
    header: &VCFHeader,
) -> HtsResult<(Vec<String>, bool)> {
    let input = crate::vcf_utils_native::getSortedSampleSetForHeader(header);
    // Java compiles the inclusion patterns before reporting missing explicit
    // names. Exclusion patterns are evaluated only after that check.
    let mut samples = filterCollectionByExpressions(input, args.values("sample-expressions"))?;
    let mut missing = Vec::new();
    for name in args.values("sample-name") {
        if !input.contains(name) {
            if !missing.contains(name) { missing.push(name.clone()); }
        } else if !samples.contains(name) {
            samples.push(name.clone());
        }
    }
    if !missing.is_empty() {
        if !enabled(args, "allow-nonoverlapping-command-line-samples", false) {
            return Err(user(format!(
                "Bad input: Samples entered on command line (through -sf or -sn) that are not present in the VCF.\n\nA list of these samples:\n\n{}\n\nTo ignore these samples, run with --allow-nonoverlapping-command-line-samples",
                missing.join(",")
            )));
        }
        if warnEnabled() {
            eprintln!("WARN  SelectVariants - Samples present on command line input that are not present in the VCF. These samples will be ignored.");
        }
    }
    let all = samples.is_empty();
    if all { samples = input.to_vec(); }
    let exclude = args.values("exclude-sample-name");
    let excluded = filterCollectionByExpressions(input, args.values("exclude-sample-expressions"))?;
    samples.retain(|name| !exclude.contains(name) && !excluded.contains(name));
    if !all { samples.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16())); }
    let noSamplesSpecified = all && exclude.is_empty() && excluded.is_empty();
    if samples.is_empty() && !noSamplesSpecified {
        return Err(user("All samples requested to be included were also requested to be excluded."));
    }
    Ok((samples, noSamplesSpecified))
}

fn createSampleTypeInclusionList(args: &ParsedArguments) -> HtsResult<Vec<VariantType>> {
    let include = args.values("select-type-to-include");
    let exclude = args.values("select-type-to-exclude");
    let parse = |value: &String| {
        VariantType::valueOf(value).map_err(|_| {
            let key = if exclude.contains(value) { "select-type-to-exclude" } else { "select-type-to-include" };
            Failure(1, format!("Argument {key} has a bad value: {value}. '{value}' is not a valid value for Type. Allowed values are Possible values: {{NO_VARIATION, SNP, MNP, INDEL, SYMBOLIC, MIXED}} "))
        })
    };
    let mut selected = if include.is_empty() {
        VariantType::values().to_vec()
    } else {
        include.iter().map(parse).collect::<HtsResult<Vec<_>>>()?
    };
    for value in exclude {
        let excluded = parse(value)?;
        selected.retain(|&ty| ty != excluded);
    }
    Ok(selected)
}
fn createVCFHeaderLineList(args: &ParsedArguments, header: &VCFHeader) -> HtsResult<Vec<Line>> {
    let mut lines = VCFUtils::smartMergeHeaders(&mut [header.clone()], true).map_err(internal)?;
    getDefaultToolVCFHeaderLines(&mut lines, args, "SelectVariants", DEFAULTS)?;
    if enabled(args, "keep-original-ac", false) {
        lines.push(VCFInfoHeaderLine::new("AC_Orig", Count::A, Type::Integer, "Original AC")
            .map_err(internal)?.into());
        lines.push(VCFInfoHeaderLine::new("AF_Orig", Count::A, Type::Float, "Original AF")
            .map_err(internal)?.into());
        lines.push(VCFInfoHeaderLine::new("AN_Orig", 1, Type::Integer, "Original AN")
            .map_err(internal)?.into());
    }
    if enabled(args, "keep-original-dp", false) {
        lines.push(VCFInfoHeaderLine::new("DP_Orig", 1, Type::Integer, "Original DP")
            .map_err(internal)?.into());
    }
    let keys = ["AC","AN","AF","DP"];
    lines.retain(|line| !matches!(line, Line::Info(i) if keys.contains(&i.getID())));
    for key in keys {
        lines.push(VCFStandardHeaderLines::getInfoLine(key).map_err(internal)?.clone().into());
    }
    let infos = args.values("drop-info-annotation");
    let formats = args.values("drop-genotype-annotation");
    lines.retain(|line| match line {
        Line::Info(i) => !infos.iter().any(|key| key == i.getID()),
        Line::Format(g) => !formats.iter().any(|key| key == g.getID()),
        _ => true,
    });
    Ok(lines)
}

struct SelectVariants<'a> {
    samples: Vec<String>,
    noSamplesSpecified: bool,
    variantFilter: CountingVariantFilter,
    infoJexls: Vec<FilterExpression<'a>>,
    genotypeJexls: Vec<FilterExpression<'a>>,
    applyJexlFiltersBeforeFilteringGenotypes: bool,
    invertSelect: bool,
    mv: Option<MendelianViolation>,
    invertMendelianViolations: bool,
    excludeFiltered: bool,
    alleleRestriction: String,
    maxIndelSize: i32,
    minIndelSize: i32,
    maxFilteredGenotypes: i32,
    minFilteredGenotypes: i32,
    maxFractionFilteredGenotypes: f64,
    minFractionFilteredGenotypes: f64,
    maxNOCALLnumber: i32,
    maxNOCALLfraction: f64,
    preserveAlleles: bool,
    removeUnusedAlternates: bool,
    keepOriginalChrCounts: bool,
    keepOriginalDepth: bool,
    setFilteredGenotypesToNocall: bool,
    excludeNonVariants: bool,
    infoAnnotationsToDrop: Vec<String>,
    genotypeAnnotationsToDrop: Vec<String>,
    pendingVariants: Vec<VC>,
    fractionToKeep: f64,
    fractionGenotypes: f64,
    randomGenerator: rupicard_jdk::java::util::random::Random,
    fullyDecode: Option<VCFHeader>,
    lenient: bool,
    discordance: Option<FeatureDataSource>,
    concordance: Option<FeatureDataSource>,
}

impl<'a> SelectVariants<'a> {
    fn onTraversalStart(
        args: &'a ParsedArguments,
        input: &VCFHeader,
        context: Option<crate::reference_context_native::ReferenceContext>,
        discordance: Option<FeatureDataSource>,
        concordance: Option<FeatureDataSource>,
    ) -> HtsResult<(Self, VCFHeader)> {
        let flag = |key| enabled(args, key, false);
        let names = input.getGenotypeSamples();
        if !names.windows(2).all(|s| s[0].encode_utf16().cmp(s[1].encode_utf16()).is_le()) {
            if names.len() > 10 && warnEnabled() {
                eprintln!("WARN  SelectVariants - Detected unsorted genotype fields on input.");
                eprintln!("WARN  SelectVariants - SelectVariants will sort the genotypes on output which could result in slow traversal as it involves genotype parsing.");
            }
            if flag("fail-on-unsorted-genotype") {
                return Err(user("Input file genotypes are unsorted and we are in strict genotype ordering validation mode."));
            }
        }
        let mut lines = createVCFHeaderLineList(args, input)?;
        let expressions = args.values("select");
        let selectNames = (0..expressions.len()).map(|i| format!("select-{i}")).collect::<Vec<_>>();
        let infoJexls = FilterExpression::compile(&selectNames, expressions, false)?;
        let genotypes = args.values("select-genotype-expressions");
        let genotypeNames = (0..genotypes.len()).map(|i| format!("genotype-select-{i}")).collect::<Vec<_>>();
        let genotypeJexls = FilterExpression::compile(&genotypeNames, genotypes, true)?;
        let (samples, noSamplesSpecified) = createSampleNameInclusionList(args, input)?;
        let selectedTypes = createSampleTypeInclusionList(args)?;
        let threshold = number(args, "mendelian-violation-qual-threshold", 0.)?;
        let mv = if flag("mendelian-violation") {
            let db = SampleDB::createSampleDBFromPedigree(args.get("pedigree"))?;
            Some(MendelianViolation::new(&db, &samples, threshold)?)
        } else { None };
        if let Some(r) = args.get("reference") {
            let reference = HtsPath::new(r).map_err(user)?;
            let dictionary = context.as_ref().ok_or("Missing reference")?.getSequenceDictionary()?;
            lines = crate::vcf_utils_native::updateHeaderContigLines(
                lines, &reference, dictionary, flag("suppress-reference-path"),
            )?;
        } else if let Some(dictionary) = input.getSequenceDictionary().map_err(internal)? {
            lines = crate::vcf_utils_native::updateHeaderContigLines(
                lines, None, &dictionary, flag("suppress-reference-path"),
            )?;
        }
        let header = VCFHeader::fromMetaDataAndSamples(lines, samples.clone()).map_err(internal)?;
        let state = Self {
            samples, noSamplesSpecified, infoJexls, genotypeJexls, mv,
            variantFilter: Self::makeVariantFilter(args, selectedTypes),
            applyJexlFiltersBeforeFilteringGenotypes: flag("apply-jexl-filters-first"),
            invertSelect: flag("invertSelect"),
            invertMendelianViolations: flag("invert-mendelian-violation"),
            excludeFiltered: flag("exclude-filtered"),
            alleleRestriction: args.get("restrict-alleles-to").unwrap_or("ALL").to_owned(),
            maxIndelSize: value(args,"max-indel-size",i32::MAX)?,
            minIndelSize: value(args,"min-indel-size",0)?,
            maxFilteredGenotypes: value(args,"max-filtered-genotypes",i32::MAX)?,
            minFilteredGenotypes: value(args,"min-filtered-genotypes",0)?,
            maxFractionFilteredGenotypes: number(args,"max-fraction-filtered-genotypes",1.)?,
            minFractionFilteredGenotypes: number(args,"min-fraction-filtered-genotypes",0.)?,
            maxNOCALLnumber: value(args,"max-nocall-number",i32::MAX)?,
            maxNOCALLfraction: number(args,"max-nocall-fraction",1.)?,
            preserveAlleles: flag("preserve-alleles"),
            removeUnusedAlternates: flag("remove-unused-alternates"),
            keepOriginalChrCounts: flag("keep-original-ac"),
            keepOriginalDepth: flag("keep-original-dp"),
            setFilteredGenotypesToNocall: flag("set-filtered-gt-to-nocall"),
            excludeNonVariants: flag("exclude-non-variants"),
            infoAnnotationsToDrop: args.values("drop-info-annotation").to_vec(),
            genotypeAnnotationsToDrop: args.values("drop-genotype-annotation").to_vec(),
            pendingVariants: Vec::new(),
            fractionGenotypes: number(args, "remove-fraction-genotypes", 0.)?,
            fractionToKeep: number(args, "select-random-fraction", 1.)?,
            randomGenerator: crate::utils::newRandomGenerator(),
            fullyDecode: flag("fully-decode").then(|| input.clone()),
            lenient: flag("lenient"),
            discordance,
            concordance,
        };
        Ok((state, header))
    }
    fn makeVariantFilter(args: &ParsedArguments, selectedTypes: Vec<VariantType>) -> CountingVariantFilter {
        let mut filter = CountingVariantFilter::new(ALLOW_ALL_VARIANTS);
        if !selectedTypes.is_empty() {
            let types = VariantTypesVariantFilter::with_ignore_non_ref(
                selectedTypes, enabled(args, "ignore-non-ref-in-types", false),
            );
            filter = filter.and(&CountingVariantFilter::new(types));
        }
        for (key, exclude) in [("keep-ids", false), ("exclude-ids", true)] {
            let ids = args.values(key);
            if !ids.is_empty() {
                let predicate = VariantIDsVariantFilter::new(ids.iter().cloned().collect());
                let counted = CountingVariantFilter::new(predicate);
                filter = if exclude { filter.and(&counted.negate()) } else { filter.and(&counted) };
            }
        }
        filter
    }

    fn apply(&mut self, mut vc: VC, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        if !self.variantFilter.test(&vc) { return Ok(()); }
        while self.pendingVariants.first().is_some_and(|p| {
            p.getStart() <= vc.getStart() || p.getContig() != vc.getContig()
        }) {
            self.poll(writer)?;
        }
        if let Some(input) = &self.fullyDecode {
            vc = vc.fullyDecode(input, self.lenient).map_err(internal)?;
        }
        if self.applyFirstRoundOfFiltering(&vc)? { return Ok(()); }
        if self.considerFilteredGenotypes() || self.considerNoCallGenotypes() {
            let (mut filtered, mut missing) = (0i32, 0i32);
            for name in &self.samples {
                if let Some(g) = vc.getGenotype(name.as_str()).map_err(internal)? {
                    filtered += i32::from(g.isFiltered() && g.getFilters().is_some_and(|f| !f.is_empty()));
                    missing += i32::from(g.isNoCall());
                }
            }
            // The filtered branch in Java divides two integers. The no-call
            // branch explicitly casts the numerator to double before division.
            let n = self.samples.len() as i32;
            let fraction = if n == 0 { 0. } else { f64::from(filtered / n) };
            let noCalls = if n == 0 { 0. } else { f64::from(missing) / f64::from(n) };
            if filtered > self.maxFilteredGenotypes || filtered < self.minFilteredGenotypes
                || fraction > self.maxFractionFilteredGenotypes || fraction < self.minFractionFilteredGenotypes
                || missing > self.maxNOCALLnumber || noCalls > self.maxNOCALLfraction {
                return Ok(());
            }
        }
        vc = self.subsetGenotypesBySampleNames(vc)?;
        if self.setFilteredGenotypesToNocall {
            let mut b = Builder::fromVariant(&vc);
            setFilteredGenotypeToNocall(&mut b, &vc, true, |_, g| {
                Ok(g.getFilters().map(str::to_owned).into_iter().collect())
            })?;
            vc = b.makeOwned().map_err(internal)?;
        }
        if self.excludeNonVariants && (!vc.isPolymorphicInSamples().map_err(internal)?
            || crate::gatk_variant_context_utils_native::isSpanningDeletionOnly(&vc)) {
            return Ok(());
        }
        if !self.applyJexlFiltersBeforeFilteringGenotypes && !self.passesJexlFilters(&vc)? {
            return Ok(());
        }
        self.add(self.dropAnnotations(vc)?);
        Ok(())
    }
    fn considerFilteredGenotypes(&self) -> bool {
        self.maxFilteredGenotypes != i32::MAX || self.minFilteredGenotypes != 0
            || self.maxFractionFilteredGenotypes != 1. || self.minFractionFilteredGenotypes != 0.
    }
    fn considerNoCallGenotypes(&self) -> bool {
        self.maxNOCALLnumber != i32::MAX || self.maxNOCALLfraction != 1.
    }
    fn applyFirstRoundOfFiltering(&mut self, vc: &VC) -> HtsResult<bool> {
        if self.excludeFiltered && vc.isFiltered() { return Ok(true); }
        if self.fractionToKeep < 1. && self.randomGenerator.nextDouble() >= self.fractionToKeep {
            return Ok(true);
        }
        if let Some(mv) = &self.mv {
            if (mv.countFamilyViolations(vc)? == 0) != self.invertMendelianViolations {
                return Ok(true);
            }
        }
        for (track, discordant) in [(&mut self.discordance, true), (&mut self.concordance, false)] {
            if let Some(track) = track {
                if !compareTrack(vc, track, &self.samples, self.noSamplesSpecified, self.excludeFiltered, discordant)? {
                    return Ok(true);
                }
            }
        }
        if (self.alleleRestriction == "BIALLELIC" && !vc.isBiallelic())
            || (self.alleleRestriction == "MULTIALLELIC" && vc.isBiallelic()) {
            return Ok(true);
        }
        if vc.getIndelLengths().is_some_and(|lengths| lengths.iter().any(|len| {
            len.wrapping_abs() > self.maxIndelSize || len.wrapping_abs() < self.minIndelSize
        })) {
            return Ok(true);
        }
        Ok(self.applyJexlFiltersBeforeFilteringGenotypes && !self.passesJexlFilters(vc)?)
    }
    fn passesJexlFilters(&self, vc: &VC) -> HtsResult<bool> {
        if self.infoJexls.is_empty() && self.genotypeJexls.is_empty() { return Ok(true); }
        let matches = |exp: &FilterExpression<'_>, g| {
            let exp = match &exp.predicate {
                Predicate::Numeric(exp) => exp,
                Predicate::Record(expr) => return Ok(expr.evaluate(vc, g)?.unwrap_or(false)),
            };
            VariantContextUtils::matchRecord(vc, g, exp, JexlMissingValueTreatment::TREAT_AS_MISMATCH)
                .map(|b| b != self.invertSelect).map_err(|e| {
                    if matches!(e, ruhtsjdk::htsjdk::variant::variantcontext::ExpressionError::UnsupportedValue { field: "INFO" }) {
                        return user(format!("Invalid JEXL expression detected for {}\nSee https://gatk.broadinstitute.org/hc/en-us/articles/360035891011-JEXL-filtering-expressions for documentation on using JEXL in GATK", exp.name()));
                    }
                    let error = expressionError(e);
                    match error.1.strip_prefix("java.lang.IllegalArgumentException: ") {
                        None => error,
                        Some(msg) => user(format!("{}\nSee https://gatk.broadinstitute.org/hc/en-us/articles/360035891011-JEXL-filtering-expressions for documentation on using JEXL in GATK", msg.lines().next().unwrap_or(msg))),
                    }
                })
        };
        for exp in &self.infoJexls {
            if matches(exp, None)? { return Ok(true); }
        }
        for exp in &self.genotypeJexls {
            for g in vc.getGenotypes().iterator().map_err(internal)? {
                if matches(exp, Some(g))? { return Ok(true); }
            }
        }
        Ok(false)
    }

    fn subsetGenotypesBySampleNames(&self, vc: VC) -> HtsResult<VC> {
        // isConcordant() applies retainAll to the live key set of the
        // HTSJDK sample map. This makes subContextFromSamples return the
        // original record when rederivation of alleles is disabled. Only
        // the requested genotype columns are written by the VCF encoder.
        if (self.noSamplesSpecified || self.concordance.is_some()) && !self.removeUnusedAlternates {
            return Ok(vc);
        }
        let sub = vc.subContextFromSamplesWithAlleles(&self.samples, self.removeUnusedAlternates)
            .map_err(internal)?;
        if sub.getNSamples() == vc.getNSamples() && sub.getNAlleles() == vc.getNAlleles() {
            return Ok(vc);
        }
        let genotypes = if sub.getNAlleles() != vc.getNAlleles() {
            Some(crate::allele_subsetting_utils::native::subsetAlleles(
                sub.getGenotypes(), 0, vc.getAlleles(), sub.getAlleles(),
                GenotypeAssignmentMethod::DO_NOT_ASSIGN_GENOTYPES,
            )?)
        } else { None };
        // Java reaches random genotype masking only after a real subset.
        // At a fraction >= 1, every draw from nextDouble() is masked.
        let genotypes = if self.fractionGenotypes >= 1. {
            let mut masked = GenotypesContext::withCapacity(sub.getNSamples()).map_err(internal)?;
            for g in genotypes.as_ref().unwrap_or(sub.getGenotypes()).iterator().map_err(internal)? {
                let call = GenotypeBuilder::fromGenotype(g)
                    .alleles(vec![Allele::NO_CALL; g.getPloidy() as usize])
                    .noGQ().make();
                masked.add(call).map_err(internal)?;
            }
            Some(masked)
        } else { genotypes };
        let mut b = Builder::fromOwnedVariant(sub);
        b.rmAttribute("MLEAC").rmAttribute("MLEAF");
        if let Some(genotypes) = genotypes { b.genotypes(genotypes); }
        let subset = if self.fullyDecode.is_some() {
            b.makeOwned().map_err(internal)?
        } else {
            self.addAnnotations(b, &vc)?
        };
        if self.preserveAlleles { Ok(subset) } else { trimAlleles(subset, true, true) }
    }

    fn addAnnotations(&self, mut b: Builder, original: &VC) -> HtsResult<VC> {
        if self.keepOriginalChrCounts {
            let alleles = b.getAlleles().map_err(internal)?;
            let order = if alleles.len() == original.getAlleles().len() {
                None
            } else {
                Some(alleles[1..].iter().map(|a| {
                    original.getAlternateAlleles().iter().position(|x| x == a)
                        .ok_or_else(|| internal("Subset allele absent from source"))
                }).collect::<HtsResult<Vec<_>>>()?)
            };
            for (old, new) in [("AC","AC_Orig"), ("AF","AF_Orig")] {
                if let Some(value) = original.getAttribute(old) {
                    b.attribute(new, getReorderedAttributes(value, order.as_deref())?);
                }
            }
            if let Some(value) = original.getAttribute("AN") {
                b.attribute("AN_Orig", value.clone());
            }
        }
        VariantContextUtils::calculateChromosomeCountsForBuilder(&mut b, false).map_err(internal)?;
        if self.keepOriginalDepth {
            if let Some(dp) = original.getAttribute("DP") {
                b.attribute("DP_Orig", dp.clone());
            }
        }
        let mut depth = None;
        for name in &self.samples {
            if let Some(g) = original.getGenotype(name.as_str()).map_err(internal)? {
                if !g.isFiltered() && g.hasDP() {
                    depth = Some(depth.unwrap_or(0i32).wrapping_add(g.getDP()));
                }
            }
        }
        if let Some(dp) = depth { b.attribute("DP", Value::Integer(dp)); }
        b.makeOwned().map_err(internal)
    }
    fn dropAnnotations(&self, vc: VC) -> HtsResult<VC> {
        if self.infoAnnotationsToDrop.is_empty() && self.genotypeAnnotationsToDrop.is_empty() {
            return Ok(vc);
        }
        let genotypes = if self.genotypeAnnotationsToDrop.is_empty() {
            None
        } else {
            let mut updated = GenotypesContext::withCapacity(vc.getNSamples()).map_err(internal)?;
            for g in vc.getGenotypes().iterator().map_err(internal)? {
                let mut attrs = g.getExtendedAttributes();
                for field in &self.genotypeAnnotationsToDrop { attrs.remove(field); }
                updated.add(GenotypeBuilder::fromGenotypeWithAttributes(g, attrs).make())
                    .map_err(internal)?;
            }
            Some(updated)
        };
        let mut b = Builder::fromOwnedVariant(vc);
        for field in &self.infoAnnotationsToDrop { b.rmAttribute(field); }
        if let Some(genotypes) = genotypes { b.genotypes(genotypes); }
        b.makeOwned().map_err(internal)
    }

    // Java PriorityQueue compares only the start, keeps the parent for ties
    // on insertion and chooses the left child for ties on removal.
    fn add(&mut self, site: VC) {
        let q = &mut self.pendingVariants;
        let mut i = q.len();
        q.push(site);
        while i > 0 {
            let parent = (i - 1) / 2;
            if q[parent].getStart() <= q[i].getStart() { break; }
            q.swap(parent, i);
            i = parent;
        }
    }
    fn poll(&mut self, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        let q = &mut self.pendingVariants;
        let first = q.swap_remove(0);
        let mut i = 0;
        while i < q.len() / 2 {
            let mut next = i * 2 + 1;
            if next + 1 < q.len() && q[next + 1].getStart() < q[next].getStart() { next += 1; }
            if q[i].getStart() <= q[next].getStart() { break; }
            q.swap(i, next);
            i = next;
        }
        writer.add(first).map_err(writerError)
    }
    fn onTraversalSuccess(&mut self, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        while !self.pendingVariants.is_empty() { self.poll(writer)?; }
        Ok(())
    }
}

fn getReorderedAttributes(value: &Value, order: Option<&[usize]>) -> HtsResult<Value> {
    let Some(order) = order else { return Ok(value.clone()); };
    let tokens = match value {
        Value::List(items) => items.clone(),
        Value::Integers(values) => values.iter().copied().map(Value::Integer).collect(),
        Value::String(text) => text.trim_end_matches(',').split(',')
            .map(|s| Value::String(s.to_owned())).collect(),
        _ => vec![value.clone()],
    };
    let reordered = order.iter().map(|&i| tokens.get(i).cloned().ok_or_else(|| {
        exception("java.lang.IllegalArgumentException",
            format!("the old attribute has an incorrect number of elements: {value:?}"))
    })).collect::<HtsResult<Vec<_>>>()?;
    Ok(Value::List(reordered))
}

fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let restrictions = ["ALL", "BIALLELIC", "MULTIALLELIC"];
    if let Some(raw) = args.get("restrict-alleles-to") {
        if !restrictions.contains(&raw) {
            return Err(Failure(1, format!(
                "Argument restrict-alleles-to has a bad value: {raw}. '{raw}' is not a valid value for NumberAlleleRestriction. Allowed values are Possible values: {{ALL, BIALLELIC, MULTIALLELIC}} "
            )));
        }
    }
    let mut tracks = Vec::new();
    for key in ["discordance", "concordance"] {
        if let Some(name) = args.get(key) {
            let tag = args.tags(key).first().and_then(Option::as_deref);
            tracks.push(FeatureDataSource::new(name, tag)?);
        }
    }
    let (mut walker, context) = VariantWalkerBase::newWithReference(args, &mut tracks)?;
    let concordance = if args.has("concordance") { tracks.pop() } else { None };
    let discordance = if args.has("discordance") { tracks.pop() } else { None };
    let (mut state, header) = SelectVariants::onTraversalStart(
        args, walker.getHeaderForVariants(), context, discordance, concordance,
    )?;
    // The intermediate-fraction branch uses an unseeded JDK generator.
    // Reject it before creating any output unless no subsetting can occur.
    if state.fractionGenotypes > 0. && state.fractionGenotypes < 1.
        && (state.removeUnusedAlternates || (state.concordance.is_none()
            && state.samples.len() != walker.getHeaderForVariants().getGenotypeSamples().len())) {
        return Err(Failure(69, "Unseeded genotype removal is not enabled.".into()));
    }
    let mut writer = walker.createVCFWriter(args)?;
    let status = writer.writeHeader(&header).map_err(writerError)
        .and_then(|_| walker.traverse(|vc| state.apply(vc, &mut *writer)))
        .and_then(|_| state.onTraversalSuccess(&mut *writer));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_usage("SelectVariants", args, OPTIONS, execute)
}
