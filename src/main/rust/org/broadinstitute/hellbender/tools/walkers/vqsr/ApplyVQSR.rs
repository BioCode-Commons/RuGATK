//! GATK 4.7.0.0 ApplyVQSR, using an indexed recalibration resource.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatFourDecimals,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_variant_context_utils_native::isSpanningDeletion,
    gatk_vcf_constants::{
        AS_CULPRIT_KEY, AS_FILTER_STATUS_KEY, AS_VQS_LOD_KEY, CULPRIT_KEY, NEGATIVE_LABEL_KEY,
        POSITIVE_LABEL_KEY, VQS_LOD_KEY,
    },
    queryname_sam::exception,
    truth_sensitivity_tranche::native::{readTranches, NamedTranche},
    variant_data_manager::checkVariationClass,
    variant_recalibration_utils::{addAlleleSpecificVQSRHeaderLines, addVQSRStandardHeaderLines},
    variant_recalibrator_argument_collection::Mode,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, Allele, VariantAttribute, VariantContext,
        VariantContextBuilder,
    },
    vcf::{VCFFilterHeaderLine, VCFHeader, VCFMetadataLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr},
    util::formatter::DoubleFormat,
};
use std::{ffi::OsStr, process::ExitCode};

const LOW_VQSLOD: &str = "LOW_VQSLOD";
const TS: &str = "truth-sensitivity-filter-level";
const LOD: &str = "lod-score-cutoff";
const AS: &str = "use-allele-specific-annotations";
const MIN_ACCEPTABLE_LOD_SCORE: f64 = -20000.0;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("variant", "V", false, true).required().taggable(),
    Spec::new("recal-file", "", false, false)
        .required()
        .taggable(),
    Spec::new("tranches-file", "", false, false).taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(TS, "ts-filter-level", false, false),
    Spec::new(AS, "AS", true, false),
    Spec::new(LOD, "", false, false),
    Spec::new("ignore-filter", "", false, true),
    Spec::new("ignore-all-filters", "", true, false),
    Spec::new("exclude-filtered", "", true, false),
    Spec::new("mode", "mode", false, false),
];

struct ApplyVQSR<'a> {
    mode: Mode,
    useASannotations: bool,
    tranches: Vec<NamedTranche>,
    cutoff: Option<f64>,
    foundSNPTranches: bool,
    foundINDELTranches: bool,
    ignoreInputFilterSet: &'a [String],
    ignoreAllFilters: bool,
    excludeFiltered: bool,
}

use crate::multi_variant_data_source_native::describe;

fn number(args: &ParsedArguments<'_>, key: &str) -> HtsResult<Option<f64>> {
    args.get(key)
        .map(|v| {
            double::parseDouble(&JStr::from(v)).map_err(|_| {
                Failure(
                    1,
                    format!(
       "Argument {key} has a bad value: {v}. Failure constructing 'Double' from the string '{v}'."),
                )
            })
        })
        .transpose()
}

impl ApplyVQSR<'_> {
    fn checkForPreviousApplyRecalRun(&mut self, lines: &[VCFMetadataLine]) -> HtsResult<()> {
        for line in lines {
            let VCFMetadataLine::Filter(filter) = line else {
                continue;
            };
            let name = filter.getID();
            if !name
                .get(..11)
                .is_some_and(|s| s.eq_ignore_ascii_case("VQSRTranche"))
            {
                continue;
            }
            let (at, flag) = match name.as_bytes().get(11) {
                Some(b'S') => (14, &mut self.foundSNPTranches),
                Some(b'I') => (16, &mut self.foundINDELTranches),
                _ => continue,
            };
            let limits = name.get(at..).ok_or_else(|| {
                exception(
                    "java.lang.StringIndexOutOfBoundsException",
                    format!("begin {at}, end {}, length {}", name.len(), name.len()),
                )
            })?;
            let mut fields: Vec<_> = limits.split("to").collect();
            while fields.last() == Some(&"") {
                fields.pop();
            }
            if let [lo, hi] = fields.as_slice() {
                if double::parseDouble(&JStr::from(*lo)).is_err()
                    || double::parseDouble(&JStr::from(hi.replace('+', "").as_str())).is_err()
                {
                    return Err(user("Poorly formatted tranche filter name does not contain two sensitivity interval end points."));
                }
                *flag = true;
            }
        }
        Ok(())
    }

    fn onTraversalStart(
        &mut self,
        args: &ParsedArguments<'_>,
        input: &VCFHeader,
        threshold: Option<f64>,
    ) -> HtsResult<VCFHeader> {
        if let Some(ts) = threshold {
            let path=args.get("tranches-file").ok_or_else(||exception("java.lang.NullPointerException",
                "Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.toPath()\" because \"f\" is null"))?;
            self.tranches = readTranches(path)?;
            // Java eagerly formats the log message for every tranche, including
            // discarded rows. Only the name can contain '%'. The closing ']'
            // of TruthSensitivityTranche.toString matters for a trailing '%'.
            for entry in &self.tranches {
                if entry.name.contains('%') {
                    DoubleFormat::parse(&format!("{}]", entry.name))
                        .and_then(|pattern| pattern.validate_no_arguments())
                        .map_err(|e| exception(e.class, e.message))?;
                }
            }
            self.tranches
                .retain(|t| t.tranche.targetTruthSensitivity >= ts);
            self.tranches.reverse();
        }
        let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
        self.checkForPreviousApplyRecalRun(&lines)?;
        addVQSRStandardHeaderLines(&mut lines)?;
        if self.useASannotations {
            addAlleleSpecificVQSRHeaderLines(&mut lines)?;
        }
        let mut samples = input.getGenotypeSamples().to_vec();
        samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        let mut add = |name: &str, text: String| -> HtsResult<()> {
            let line = VCFFilterHeaderLine::new(name, &text)
                .map_err(internal)?
                .into();
            if !lines.contains(&line) {
                lines.push(line);
            }
            Ok(())
        };
        if let Some(ts) = threshold {
            if self.cutoff.is_some() {
                return Err(user("Arguments --truth-sensitivity-filter-level and --lod-score-cutoff are mutually exclusive. Please only specify one option."));
            }
            for pair in self.tranches.windows(2) {
                let t = &pair[0];
                add(
                    &t.name,
                    format!(
                        "Truth sensitivity tranche level for {} model at VQS Lod: {} <= x < {}",
                        t.model.name(),
                        double::toString(t.tranche.data.minVQSLod),
                        double::toString(pair[1].tranche.data.minVQSLod)
                    ),
                )?;
            }
            let t=self.tranches.first().ok_or_else(||user(format!("No tranches were found in the file or were above the truth sensitivity filter level {}",double::toString(ts))))?;
            add(
                &format!("{}+", t.name),
                format!(
                    "Truth sensitivity tranche level for {} model at VQS Lod < {}",
                    t.model.name(),
                    double::toString(t.tranche.data.minVQSLod)
                ),
            )?;
        } else {
            add(
                LOW_VQSLOD,
                format!("VQSLOD < {}", double::toString(self.cutoff.unwrap_or(0.))),
            )?;
        }
        getDefaultToolVCFHeaderLines(
            &mut lines,
            args,
            "ApplyVQSR",
            &[
                ("recal-file", None),
                ("tranches-file", None),
                ("output", None),
                (TS, None),
                (AS, Some("false")),
                (LOD, None),
                ("ignore-filter", None),
                ("ignore-all-filters", Some("false")),
                ("exclude-filtered", Some("false")),
                ("mode", Some("SNP")),
            ],
        )?;
        VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)
    }

    fn generateFilterString(&self, lod: f64) -> String {
        if self.tranches.is_empty() {
            return if lod < self.cutoff.unwrap_or(0.) {
                LOW_VQSLOD
            } else {
                "PASS"
            }
            .to_owned();
        }
        for (i, t) in self.tranches.iter().enumerate().rev() {
            if lod >= t.tranche.data.minVQSLod {
                return if i + 1 == self.tranches.len() {
                    "PASS".to_owned()
                } else {
                    t.name.clone()
                };
            }
        }
        format!("{}+", self.tranches[0].name)
    }
    fn getMatchingRecalVC<'a>(
        target: &VariantContext,
        recals: &[&'a VariantContext],
        allele: Option<&Allele>,
    ) -> HtsResult<Option<&'a VariantContext>> {
        for &r in recals {
            if target.getEnd() != r.getEnd() {
                continue;
            }
            if let Some(alt) = allele {
                if alt != r.getAlternateAllele(0).map_err(internal)? {
                    continue;
                }
            }
            return Ok(Some(r));
        }
        Ok(None)
    }

    fn copyLabels(builder: &mut VariantContextBuilder, r: &VariantContext) {
        for key in [POSITIVE_LABEL_KEY, NEGATIVE_LABEL_KEY] {
            if r.hasAttribute(key) {
                builder.attribute(key, true);
            }
        }
    }

    fn doSiteSpecificFiltering(
        &self,
        vc: &VariantContext,
        recals: &[&VariantContext],
        builder: &mut VariantContextBuilder,
        name: &str,
    ) -> HtsResult<String> {
        let r=Self::getMatchingRecalVC(vc,recals,None)?.ok_or_else(||user(format!("Encountered input variant which isn't found in the input recal file. Please make sure VariantRecalibrator and ApplyVQSR were run on the same set of input variants. First seen at: {}",describe(vc,name))))?;
        let value=r.getAttributeAsString(VQS_LOD_KEY,None).ok_or_else(||user(format!("Encountered a malformed record in the input recal file. There is no lod for the record at: {}",describe(vc,name))))?;
        let score=double::parseDouble(&JStr::from(value.as_str())).map_err(|_|user(format!("Encountered a malformed record in the input recal file. The lod is unreadable for the record at: {}",describe(vc,name))))?;
        builder.attribute(VQS_LOD_KEY, score);
        builder.attribute(
            CULPRIT_KEY,
            r.getAttribute(CULPRIT_KEY)
                .cloned()
                .unwrap_or(VariantAttribute::Null),
        );
        Self::copyLabels(builder, r);
        Ok(self.generateFilterString(score))
    }

    fn parseFilterLowerLimit(value: &str) -> f64 {
        // The release uses VQSRTranche\S+(\d+\.\d+)to(\d+\.\d+).
        // The initial greedy \S+ leaves only the last digit before the point.
        for (i, _) in value.match_indices("VQSRTranche") {
            let tail = value[i + 11..]
                .split(|c: char| c.is_ascii_whitespace() || c == '\x0b')
                .next()
                .unwrap_or("");
            for (at, _) in tail.rmatch_indices("to") {
                let Some((integer, fraction)) = tail[at + 2..].split_once('.') else {
                    continue;
                };
                if integer.is_empty()
                    || !integer.bytes().all(|c| c.is_ascii_digit())
                    || !fraction.as_bytes().first().is_some_and(u8::is_ascii_digit)
                {
                    continue;
                }
                let Some(dot) = tail[..at].rfind('.') else {
                    continue;
                };
                if dot < 2
                    || dot + 1 >= at
                    || !tail.as_bytes()[dot - 1].is_ascii_digit()
                    || !tail[dot + 1..at].bytes().all(|c| c.is_ascii_digit())
                {
                    continue;
                }
                return double::parseDouble(&JStr::from(&tail[dot - 1..at])).unwrap_or(-1.);
            }
        }
        -1.
    }

    fn prior(value: &str) -> String {
        value
            .chars()
            .filter(|c| !matches!(c, '[' | ']' | '\x0b') && !c.is_ascii_whitespace())
            .collect::<String>()
            .trim_matches(|c| c <= ' ')
            .to_owned()
    }

    fn generateFilterStringFromAlleles(&self, vc: &VariantContext, bestLod: f64) -> String {
        let both = (self.mode == Mode::SNP && self.foundINDELTranches)
            || (self.mode == Mode::INDEL && self.foundSNPTranches);
        if !both && (vc.isMixed() || !checkVariationClass(vc, None, self.mode)) {
            return ".".to_owned();
        }
        let mut filter = self.generateFilterString(bestLod);
        if filter == "PASS" {
            return filter;
        }
        if let Some(previous) = vc
            .getAttributeAsString(AS_FILTER_STATUS_KEY, None)
            .filter(|s| s != ".")
        {
            let mut lower = Self::parseFilterLowerLimit(&filter);
            for v in previous.split(',') {
                let prior = Self::prior(v);
                if prior == "PASS" {
                    return prior;
                }
                let candidate = Self::parseFilterLowerLimit(&prior);
                if candidate != -1. && candidate < lower {
                    filter = prior;
                    lower = candidate;
                }
            }
        }
        filter
    }

    fn doAlleleSpecificFiltering(
        &self,
        vc: &VariantContext,
        recals: &[&VariantContext],
        builder: &mut VariantContextBuilder,
        name: &str,
    ) -> HtsResult<String> {
        let mut best = MIN_ACCEPTABLE_LOD_SCORE;
        let keys = [AS_CULPRIT_KEY, AS_VQS_LOD_KEY, AS_FILTER_STATUS_KEY];
        let prior = self.foundINDELTranches || self.foundSNPTranches;
        let previous = keys.map(|key| {
            if !prior {
                return Vec::new();
            }
            let raw = vc.getAttributeAsString(key, None).unwrap_or_default();
            let mut fields = raw.split(',').map(str::to_owned).collect::<Vec<_>>();
            while fields.last().is_some_and(String::is_empty) {
                fields.pop();
            }
            fields
        });
        let mut result: [Vec<String>; 3] = Default::default();
        for (i, alt) in vc.getAlternateAlleles().iter().enumerate() {
            let mut fields = ["NA".to_owned(), "NaN".to_owned(), "NA".to_owned()];
            if !checkVariationClass(vc, Some(alt), self.mode) {
                if prior {
                    if i >= previous[0].len() {
                        continue;
                    }
                    for (f, v) in fields.iter_mut().zip(&previous) {
                        *f = Self::prior(v.get(i).ok_or_else(|| {
                            exception(
                                "java.lang.ArrayIndexOutOfBoundsException",
                                format!("Index {i} out of bounds for length {}", v.len()),
                            )
                        })?);
                    }
                }
            } else if !isSpanningDeletion(alt) {
                let r=Self::getMatchingRecalVC(vc,recals,Some(alt))?.ok_or_else(||user(format!("Encountered input allele which isn't found in the input recal file. Please make sure VariantRecalibrator and ApplyVQSR were run on the same set of input variants with flag -AS. First seen at: {}",describe(vc,name))))?;
                let lod = r
                    .getAttributeAsDouble(VQS_LOD_KEY, MIN_ACCEPTABLE_LOD_SCORE)
                    .map_err(internal)?;
                if lod > best {
                    best = lod;
                }
                fields = [
                    r.getAttributeAsString(CULPRIT_KEY, None)
                        .unwrap_or_else(|| ".".to_owned()),
                    formatFourDecimals(lod),
                    self.generateFilterString(lod),
                ];
                Self::copyLabels(builder, r);
            }
            for (out, f) in result.iter_mut().zip(fields) {
                out.push(f);
            }
        }
        for (key, fields) in keys.into_iter().zip(result).rev() {
            if !fields.is_empty() {
                builder.attribute(key, fields.join(","));
            }
        }
        Ok(self.generateFilterStringFromAlleles(vc, best))
    }

    fn apply(
        &self,
        vc: VariantContext,
        name: &str,
        recal: &mut FeatureDataSource,
        writer: &mut dyn VariantContextWriter,
    ) -> HtsResult<()> {
        let pos = vc.getStart();
        let mut build = || -> HtsResult<Option<VariantContext>> {
            let mut recals = recal.getValues(
                vc.getContig(),
                pos,
                vc.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
            )?;
            let evaluate = self.useASannotations || checkVariationClass(&vc, None, self.mode);
            let accept = self.ignoreAllFilters
                || !vc.isFiltered()
                || (!self.ignoreInputFilterSet.is_empty()
                    && vc
                        .getFilters()
                        .iter()
                        .all(|s| self.ignoreInputFilterSet.contains(s)));
            if !evaluate || !accept {
                return Ok(None);
            }
            let mut b = VariantContextBuilder::fromVariant(&vc);
            let records = recals
                .by_ref()
                .filter(|x| x.getStart() == pos)
                .collect::<Vec<_>>();
            let status = if self.useASannotations {
                self.doAlleleSpecificFiltering(&vc, &records, &mut b, name)?
            } else {
                self.doSiteSpecificFiltering(&vc, &records, &mut b, name)?
            };
            match status.as_str() {
                "PASS" => b.passFilters(),
                "." => b.unfiltered(),
                filter => b.filters([filter]),
            };
            b.makeOwned().map(Some).map_err(internal)
        };
        let record = build().map_err(|err| {
            let cause = if err.0 == 2 {
                format!(
                    "org.broadinstitute.hellbender.exceptions.UserException: {}",
                    err.1
                )
            } else {
                err.1
            };
            exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!(
                    "Exception thrown at {}:{} {}\nCaused by: {cause}",
                    vc.getContig(),
                    pos,
                    describe(&vc, name)
                ),
            )
        })?;
        match record {
            Some(v) if self.excludeFiltered && v.isFiltered() => Ok(()),
            Some(v) => writer.add(v).map_err(writerError),
            None => writer.add(vc).map_err(writerError),
        }
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mode = args.get("mode").unwrap_or("SNP");
    let mode=Mode::valueOf(mode).ok_or_else(||Failure(1,format!("Argument mode has a bad value: {mode}. '{mode}' is not a valid value for Mode. Allowed values are Possible values: {{SNP, INDEL, BOTH}} ")))?;
    let threshold = number(args, TS)?;
    let mut tool = ApplyVQSR {
        mode,
        useASannotations: enabled(args, AS, false),
        tranches: Vec::new(),
        cutoff: number(args, LOD)?,
        foundSNPTranches: false,
        foundINDELTranches: false,
        ignoreInputFilterSet: args.values("ignore-filter"),
        ignoreAllFilters: enabled(args, "ignore-all-filters", false),
        excludeFiltered: enabled(args, "exclude-filtered", false),
    };
    let mut resources = Vec::new();
    let mut source = VariantWalkerBase::newMulti(args, &mut resources)?;
    let recal = resources
        .first_mut()
        .ok_or_else(|| internal("Missing recalibration resource"))?;
    let mut inputs =
        crate::multi_variant_data_source_native::MultiVariantDataSource::new(args, &mut source)?;
    let header = tool.onTraversalStart(args, inputs.getHeader(&source), threshold)?;
    let mut writer = source.createWriter(args, args.get("output").unwrap(), false, true)?;
    let status = writer
        .writeHeader(&header)
        .map_err(writerError)
        .and_then(|()| {
            inputs.traverse(&mut source, |v, name| {
                tool.apply(v, name, recal, writer.as_mut())
            })
        });
    let closed = writer.close().map_err(writerError);
    status?;
    closed?;
    inputs.close()?;
    source.close()
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
