//! Shared variant filtering, label matching and sites-only VCF emission.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::{isAlleleInList, isSpanningDeletion},
    labeled_variant_annotations_datum::{LabeledVariantAnnotationsDatum as Datum, Metadata},
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, writerError, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
    vqsr_variant_type::VariantType,
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, VariantContext, VariantContextBuilder,
        },
        vcf::{
            VCFFilterHeaderLine, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType,
            VCFInfoHeaderLine,
        },
    },
};
use rupicard_barclay::argparser::{
    command_line_argument_parser::ParsedArguments, tagged_argument_parser::ParsedArgument,
};
use std::collections::BTreeSet;

const MINIMAL: &str = "START_POSITION_AND_MINIMAL_REPRESENTATION";
const GIVEN: &str = "START_POSITION_AND_GIVEN_REPRESENTATION";
const START: &str = "START_POSITION";
pub(crate) fn warn(message: impl std::fmt::Display) {
    if crate::command_line_program_native::warnEnabled() {
        eprintln!("WARN  ExtractVariantAnnotations - {message}");
    }
}
fn badEnum(name: &str, value: &str, kind: &str, allowed: &str) -> Failure {
    Failure(1,format!("Argument {name} has a bad value: {value}. '{value}' is not a valid value for {kind}. Allowed values are Possible values: {{{allowed}}} "))
}
pub(crate) struct LabeledVariantAnnotationsWalker<'a> {
    pub modes: Vec<VariantType>,
    pub resourceLabels: Vec<String>,
    pub useASAnnotations: bool,
    strategy: &'a str,
    ignoreAllFilters: bool,
    ignoreInputFilters: &'a [String],
    trustAllPolymorphic: bool,
    labels: Vec<Vec<String>>,
    resources: Vec<FeatureDataSource>,
}

impl<'a> LabeledVariantAnnotationsWalker<'a> {
    pub(crate) fn new(
        args: &'a ParsedArguments<'_>,
        resources: Vec<FeatureDataSource>,
        input: &VCFHeader,
    ) -> HtsResult<Self> {
        Self::onTraversalStart(args, resources, input, |msg| warn(msg))
    }

    pub(crate) fn onTraversalStart(
        args: &'a ParsedArguments<'_>,
        resources: Vec<FeatureDataSource>,
        input: &VCFHeader,
        warn: impl Fn(&str),
    ) -> HtsResult<Self> {
        let mut modes = Vec::new();
        for s in args.values("mode") {
            let t = match s.as_str() {
                "SNP" => VariantType::SNP,
                "INDEL" => VariantType::INDEL,
                v => return Err(badEnum("mode", v, "VariantType", "SNP, INDEL")),
            };
            if !modes.contains(&t) {
                modes.push(t);
            }
        }
        if modes.is_empty() {
            modes = vec![VariantType::SNP, VariantType::INDEL];
        }
        let mut strategy = args.get("resource-matching-strategy").unwrap_or(START);
        if !matches!(strategy, MINIMAL | GIVEN | START) {
            return Err(badEnum("resource-matching-strategy",strategy,"ResourceMatchingStrategy",
            "START_POSITION, START_POSITION_AND_GIVEN_REPRESENTATION, START_POSITION_AND_MINIMAL_REPRESENTATION"));
        }
        let mut labels = Vec::new();
        let mut resourceLabels = Vec::<String>::new();
        for tag in args.tags("resource") {
            let mut selected = Vec::new();
            if let Some(raw) = tag {
                let parsed =
                    ParsedArgument::of("resource", raw).map_err(|e| Failure(1, e.to_string()))?;
                for (key, value) in parsed.attributes {
                    if value == "true" {
                        resourceLabels.push(key.clone());
                        selected.push(key);
                    }
                }
            }
            labels.push(selected);
        }
        resourceLabels.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        resourceLabels.dedup();
        if resourceLabels.iter().any(|s| s == "snp") {
            return Err(user(
                "Bad input: The resource label \"snp\" is reserved for labeling variant types.",
            ));
        }
        let mut useASAnnotations = false;
        for name in args.values("annotation") {
            let info=input.getInfoHeaderLine(name).ok_or_else(||exception("java.lang.NullPointerException",
            "Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.getInfoHeaderLine(String)\" is null"))?;
            if info.getCountType() == VCFHeaderLineCount::A {
                useASAnnotations = true;
                break;
            }
        }
        if useASAnnotations && strategy != MINIMAL {
            warn("The resource-matching-strategy argument is ignored when allele-specific annotations are requested. The START_POSITION_AND_MINIMAL_REPRESENTATION strategy will be used.");
            strategy = MINIMAL;
        }
        Ok(Self {
            modes,
            resourceLabels,
            useASAnnotations,
            strategy,
            trustAllPolymorphic: !enabled(args, "do-not-trust-all-polymorphic", false),
            ignoreAllFilters: enabled(args, "ignore-all-filters", false),
            ignoreInputFilters: args.values("ignore-filter"),
            labels,
            resources,
        })
    }

    pub(crate) fn constructVCFHeader(
        &self,
        args: &ParsedArguments<'_>,
        source: &VariantWalkerBase,
    ) -> HtsResult<VCFHeader> {
        let mut lines = Vec::new();
        for label in &self.resourceLabels {
            let description = format!("This site was labeled as {label} according to resources");
            lines.push(
                VCFInfoHeaderLine::new(label, 0, VCFHeaderLineType::Flag, &description)
                    .map_err(internal)?
                    .into(),
            );
        }
        lines.push(
            VCFFilterHeaderLine::new(
                "PASS",
                "Site contains at least one allele that passes filters",
            )
            .map_err(internal)?
            .into(),
        );
        let dict = source.getBestAvailableSequenceDictionary();
        if let (Some(d), Some(path)) = (dict, args.get("reference")) {
            lines = crate::vcf_utils_native::updateHeaderContigLines(
                lines,
                &HtsPath::new(path).map_err(user)?,
                d,
                true,
            )?;
        }
        let mut declarations = vec![
            ("maximum-number-of-unlabeled-variants", Some("0")),
            ("reservoir-sampling-random-seed", Some("0")),
            ("output", None),
            ("resource", None),
            ("annotation", None),
            ("mode", Some("SNP")),
        ];
        if !args.has("mode") {
            declarations.push(("mode", Some("INDEL")));
        }
        declarations.extend([
            ("ignore-filter", None),
            ("ignore-all-filters", Some("false")),
            ("do-not-trust-all-polymorphic", Some("false")),
            ("resource-matching-strategy", Some(START)),
            ("omit-alleles-in-hdf5", Some("false")),
            ("do-not-gzip-vcf-output", Some("false")),
        ]);
        getDefaultToolVCFHeaderLines(&mut lines, args, "ExtractVariantAnnotations", &declarations)?;
        let mut header = VCFHeader::fromMetaData(lines);
        if let (Some(d), None) = (dict, args.get("reference")) {
            header.setSequenceDictionary(d).map_err(internal)?;
        }
        Ok(header)
    }

    pub(crate) fn writeExtractedVariantToVCF(
        writer: &mut dyn VariantContextWriter,
        vc: &VariantContext,
        metadata: &[Datum],
    ) -> HtsResult<()> {
        let alleles = std::iter::once(vc.getReference())
            .chain(metadata.iter().flat_map(|m| &m.metadata.altAlleles))
            .cloned()
            .collect::<Vec<_>>();
        let mut builder = VariantContextBuilder::withLocation(
            vc.getSource().unwrap_or_default(),
            vc.getContig(),
            i64::from(vc.getStart()),
            i64::from(vc.getEnd()),
            alleles,
        );
        for label in metadata.iter().flat_map(|m| &m.metadata.labels) {
            builder.attribute(label.as_str(), true);
        }
        writer
            .add(builder.makeOwned().map_err(internal)?)
            .map_err(writerError)
    }

    pub(crate) fn extractVariantMetadata(
        &mut self,
        vc: &VariantContext,
        extractUnlabeled: bool,
    ) -> HtsResult<Vec<Metadata>> {
        let mut result = Vec::new();
        if !self.ignoreAllFilters
            && vc.isFiltered()
            && !vc
                .getFilters()
                .iter()
                .all(|f| self.ignoreInputFilters.contains(f))
        {
            return Ok(result);
        }
        if !self.useASAnnotations {
            let variantType = VariantType::getVariantType(vc)?;
            if self.modes.contains(&variantType) {
                let labels = self.findMatchingResourceLabels(vc, None)?;
                if extractUnlabeled || !labels.is_empty() {
                    result.push(Metadata {
                        variantType,
                        labels,
                        altAlleles: vc.getAlternateAlleles().to_vec(),
                    });
                }
            }
        } else {
            for alt in vc.getAlternateAlleles() {
                if isSpanningDeletion(alt) {
                    continue;
                }
                let variantType = VariantType::getAlleleSpecificVariantType(vc, alt);
                if !self.modes.contains(&variantType) {
                    continue;
                }
                let labels = self.findMatchingResourceLabels(vc, Some(alt))?;
                if extractUnlabeled || !labels.is_empty() {
                    result.push(Metadata {
                        variantType,
                        labels,
                        altAlleles: vec![alt.clone()],
                    });
                }
            }
        }
        Ok(result)
    }

    fn findMatchingResourceLabels(
        &mut self,
        vc: &VariantContext,
        alt: Option<&Allele>,
    ) -> HtsResult<BTreeSet<String>> {
        let mut matching = BTreeSet::new();
        for (resource, labels) in self.resources.iter_mut().zip(&self.labels) {
            for other in resource.getValues(
                vc.getContig(),
                vc.getStart(),
                vc.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
            )? {
                if other.getStart() == vc.getStart()
                    && Self::isMatchingVariant(
                        vc,
                        other,
                        alt,
                        self.trustAllPolymorphic,
                        self.strategy,
                    )?
                {
                    matching.extend(labels.iter().cloned());
                }
            }
        }
        Ok(matching)
    }

    fn isMatchingVariant(
        vc: &VariantContext,
        resource: &VariantContext,
        alt: Option<&Allele>,
        trust: bool,
        strategy: &str,
    ) -> HtsResult<bool> {
        if resource.isFiltered()
            || !resource.isVariant()
            || !VariantType::checkVariantType(vc, resource)?
            || (!trust
                && resource.hasGenotypes()
                && !resource.isPolymorphicInSamples().map_err(internal)?)
        {
            return Ok(false);
        }
        if strategy == START {
            return Ok(true);
        }
        if strategy == GIVEN {
            return Ok(vc
                .getAlternateAlleles()
                .iter()
                .any(|a| resource.getAlternateAlleles().contains(a)));
        }
        let choices = alt
            .map(std::slice::from_ref)
            .unwrap_or_else(|| vc.getAlternateAlleles());
        for a in choices {
            let matched = isAlleleInList(
                vc.getReference(),
                a,
                resource.getReference(),
                resource.getAlternateAlleles(),
            )
            .map_err(|e| {
                if e.1.starts_with("java.lang.IllegalStateException") {
                    exception(
                        "java.lang.IllegalStateException",
                        format!(
                            "Reference allele mismatch at position {}:{}: ",
                            resource.getContig(),
                            resource.getStart()
                        ),
                    )
                } else {
                    e
                }
            })?;
            if matched {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
