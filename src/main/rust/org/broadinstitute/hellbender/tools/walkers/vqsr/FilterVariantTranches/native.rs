//! Two-pass FilterVariantTranches on local VCF files and indexed resources.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::isAlleleInList,
    gatk_vcf_constants::CNN_2D_KEY,
    queryname_sam::exception,
    tranche::doubleCompare,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, VariantAttribute as Value, VariantContext, VariantContextBuilder,
    },
    vcf::{VCFFilterHeaderLine, VCFHeader, VCFMetadataLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const TOOL: &str = "FilterVariantTranches";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("snp-tranche", "snp-tranche", false, true),
    Spec::new("indel-tranche", "indel-tranche", false, true),
    Spec::new("resource", "", false, true).required().taggable(),
    Spec::new("info-key", "info-key", false, false),
    Spec::new("invalidate-previous-filters", "", true, false),
];
const COMMAND: &[(&str, Option<&str>)] = &[
    ("output", None), ("snp-tranche", Some("99.95")),
    ("indel-tranche", Some("99.4")), ("resource", None),
    ("info-key", Some(CNN_2D_KEY)), ("invalidate-previous-filters", Some("false")),
];

struct Tranches {
    kind: &'static str,
    tranches: Vec<f64>,
    keys: Vec<String>,
    resourceScores: Vec<f64>,
    cutoffs: Vec<f64>,
    scored: i32,
}

impl Tranches {
    fn new(args: &ParsedArguments<'_>, kind: &'static str, key: &str, default: f64) -> HtsResult<Self> {
        let tranches = if args.has(key) {
            args.values(key).iter().map(|s|
                double::parseDouble(&JStr::from(s.as_str())).map_err(|_| Failure(1, format!(
                    "Argument {key} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
                )))
            ).collect::<HtsResult<_>>()?
        } else { vec![default] };
        Ok(Self { kind, tranches, keys: Vec::new(), resourceScores: Vec::new(), cutoffs: Vec::new(), scored: 0 })
    }

    fn validateTranches(&mut self) -> HtsResult<()> {
        // NaN passes both ordered comparisons in Java.
        if self.tranches.is_empty() || self.tranches.iter().any(|&v| v < 0.0 || v >= 100.0) {
            return Err(Failure(1, "At least 1 tranche value must be given and all tranches must be greater than 0 and less than 100.".into()));
        }
        self.tranches.sort_by(|a,b| doubleCompare(*a,*b));
        self.tranches.dedup_by(|a,b| doubleCompare(*a,*b).is_eq());
        Ok(())
    }

    fn addTrancheHeaderFields(&mut self, key: &str, meta: &mut Vec<VCFMetadataLine>) -> HtsResult<()> {
        let kind = self.kind;
        for (i, &lo) in self.tranches.iter().enumerate() {
            let hi = self.tranches.get(i+1).copied().unwrap_or(100.0);
            let (lo,hi) = (formatTwoDecimals(lo), formatTwoDecimals(hi));
            let name = format!("{key}_{kind}_Tranche_{lo}_{hi}");
            let description = format!("{kind} truth resource sensitivity between {lo} and {hi} for info key {key}");
            meta.push(VCFFilterHeaderLine::new(&name, &description).map_err(internal)?.into());
            self.keys.push(name);
        }
        Ok(())
    }

    fn makeCutoffs(&mut self) {
        self.resourceScores.sort_by(|a,b| doubleCompare(*b,*a));
        if !self.resourceScores.is_empty() {
            for &t in &self.tranches {
                let index = (t / 100.0 * (self.resourceScores.len()-1) as f64) as i32;
                self.cutoffs.push(self.resourceScores[index as usize]);
            }
        }
    }

    fn filterStringFromScore(&self, score: f64) -> Option<&str> {
        if !self.cutoffs.first().is_some_and(|&c| score <= c) {
            return None;
        }
        let i = self.cutoffs.iter().skip(1).take_while(|&&c| !(score > c)).count();
        Some(&self.keys[i])
    }
}

fn score(vc: &VariantContext, key: &str) -> HtsResult<f64> {
    let class = match vc.getAttribute(key) {
        Some(Value::String(s)) => return double::parseDouble(&JStr::from(s.as_str())).map_err(|_| {
            exception("java.lang.NumberFormatException", format!("For input string: \"{s}\""))
        }),
        Some(Value::Boolean(_)) => "java.lang.Boolean",
        Some(Value::Integer(_)) => "java.lang.Integer",
        Some(Value::Float(_)) => "java.lang.Float",
        Some(Value::Double(_)) => "java.lang.Double",
        Some(Value::List(_)) => "java.util.ArrayList",
        _ => return Err(Failure(69, format!("Unsupported value type for {key}"))),
    };
    Err(exception("java.lang.ClassCastException", format!(
        "class {class} cannot be cast to class java.lang.String ({class} and java.lang.String are in module java.base of loader 'bootstrap')"
    )))
}

struct FilterVariantTranches<'a> {
    infoKey: &'a str,
    removeOldFilters: bool,
    snps: Tranches,
    indels: Tranches,
    resources: Vec<FeatureDataSource>,
}

impl FilterVariantTranches<'_> {
    fn firstPassApply(&mut self, variant: &VariantContext) -> HtsResult<()> {
        if !variant.hasAttribute(self.infoKey) { return Ok(()); }
        let snp = variant.isSNP();
        if snp {
            self.snps.scored = self.snps.scored.wrapping_add(1);
        } else if variant.isIndel() {
            self.indels.scored = self.indels.scored.wrapping_add(1);
        }
        for source in &mut self.resources {
            for v in source.getValues(variant.getContig(), variant.getStart(), variant.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)? {
                if variant.getStart() != v.getStart() { continue; }
                for a in variant.getAlternateAlleles() {
                    let matches = isAlleleInList(variant.getReference(), a, v.getReference(), v.getAlternateAlleles())
                        .map_err(|e| if e.1.starts_with("java.lang.IllegalStateException:") {
                            user(format!("Bad input: The provided variant file(s) have inconsistent references for the same position(s) at {}:{}, {} in input vs. {} in resource",
                                v.getContig(), v.getStart(), variant.getReference(), v.getReference()))
                        } else { e })?;
                    if matches {
                        let category = if snp { &mut self.snps } else { &mut self.indels };
                        category.resourceScores.push(score(variant, self.infoKey)?);
                        return Ok(());
                    }
                }
            }
        }
        Ok(())
    }

    fn afterFirstPass(&mut self) -> HtsResult<()> {
        if self.snps.scored == 0 && self.indels.scored == 0 {
            return Err(user(format!("Bad input: VCF contains no variants or no variants with INFO score key \"{}\"", self.infoKey)));
        }
        if self.snps.resourceScores.is_empty() && self.indels.resourceScores.is_empty() {
            return Err(user("Bad input: Neither SNP nor indel resource contains variants overlapping input.  Filtering cannot be performed."));
        }
        for (category, name, matching) in [(&mut self.snps, "SNPs", "SNPs"), (&mut self.indels, "Indels", "indels")] {
            if category.scored > 0 && category.resourceScores.is_empty() {
                return Err(user(format!("Bad input: {name} are present in input VCF, but cannot be filtered because no overlapping {matching} were found in the resources.")));
            }
            category.makeCutoffs();
        }
        Ok(())
    }

    fn secondPassApply(&self, variant: VariantContext, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        let filter = if variant.hasAttribute(self.infoKey) {
            let value = score(&variant, self.infoKey)?;
            if variant.isSNP() {
                self.snps.filterStringFromScore(value)
            } else if variant.isIndel() {
                self.indels.filterStringFromScore(value)
            } else { None }
        } else { None };
        // For an unchanged PASS record, Java's builder checks the end and
        // the empty filter set. Bypass the deep INFO clone only if the
        // ordinary REF span proves that check, leaving END to the builder.
        if filter.is_none() && variant.filtersWereApplied() && !variant.isFiltered()
            && !variant.hasAttribute("END")
            && i64::from(variant.getEnd()) - i64::from(variant.getStart()) + 1
                == i64::from(variant.getReference().length())
        {
            return writer.add(variant).map_err(internal);
        }
        let mut builder = VariantContextBuilder::fromVariant(&variant);
        if self.removeOldFilters { builder.unfiltered(); }
        if let Some(name) = filter { builder.filter(name).map_err(internal)?; }
        if builder.getFilters().is_none_or(|v| v.is_empty()) { builder.passFilters(); }
        writer.add(builder.makeOwned().map_err(internal)?).map_err(internal)
    }

    fn writeVCFHeader(&mut self, input: &VCFHeader, args: &ParsedArguments<'_>,
                      writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
        if input.getInfoHeaderLine(self.infoKey).is_none() {
            return Err(user(format!("Input VCF does not contain a header line for specified info key:{}", self.infoKey)));
        }
        if self.removeOldFilters {
            lines.retain(|line| !matches!(line, VCFMetadataLine::Filter(_)));
        }
        self.snps.addTrancheHeaderFields(self.infoKey, &mut lines)?;
        self.indels.addTrancheHeaderFields(self.infoKey, &mut lines)?;
        getDefaultToolVCFHeaderLines(&mut lines, args, TOOL, COMMAND)?;
        let mut samples = input.getGenotypeSamples().to_vec();
        samples.sort_by(|a,b| a.encode_utf16().cmp(b.encode_utf16()));
        let header = VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)?;
        writer.writeHeader(&header).map_err(internal)
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut tool = FilterVariantTranches {
        infoKey: args.get("info-key").unwrap_or(CNN_2D_KEY),
        removeOldFilters: enabled(args, "invalidate-previous-filters", false),
        snps: Tranches::new(args, "SNP", "snp-tranche", 99.95)?,
        indels: Tranches::new(args, "INDEL", "indel-tranche", 99.4)?,
        resources: Vec::new(),
    };
    let mut source = VariantWalkerBase::new(args, &mut tool.resources)?;
    tool.snps.validateTranches()?;
    tool.indels.validateTranches()?;
    let mut writer = source.createVCFWriter(args)?;
    let status = tool.writeVCFHeader(source.getHeaderForVariants(), args, &mut *writer)
        .and_then(|()| source.traverse(|v| tool.firstPassApply(&v)))
        .and_then(|()| tool.afterFirstPass())
        .and_then(|()| source.traverse(|v| tool.secondPassApply(v, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    source.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
