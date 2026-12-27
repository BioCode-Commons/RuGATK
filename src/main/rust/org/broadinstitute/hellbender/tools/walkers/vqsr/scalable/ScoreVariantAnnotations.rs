//! Two complete LabeledVariantAnnotationsWalker passes as in GATK 4.7.0.0.
//! The model itself remains the original Python implementation. Model pickle
//! files and user-supplied backend scripts must come from trusted sources.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatFourDecimals,
    copy_number_argument_validation_utils::validateOutputFiles,
    failure::{Failure, HtsResult},
    hdf5_file::HDF5File,
    labeled_variant_annotations_data::{LabeledVariantAnnotationsData as Data, SNP_LABEL},
    labeled_variant_annotations_walker::LabeledVariantAnnotationsWalker as Walker,
    python_script_executor::PythonScriptExecutor,
    python_variant_annotations_scorer::{
        PythonVariantAnnotationsScorer as Scorer, PYTHON_SCORER_PKL_SUFFIX,
    },
    queryname_sam::exception,
    script_executor::ScriptExecutor,
    train_variant_annotations_model::{
        badEnum, canReadFile, TemporaryFiles, CALIBRATION_SCORES_HDF5_SUFFIX,
        ISOLATION_FOREST_PYTHON_SCRIPT,
    },
    variant_annotations_model_backend::VariantAnnotationsModelBackend as Backend,
    variant_annotations_scorer::{
        createScoreToCalibrationSensitivityConverter, readScores, writeScores,
        VariantAnnotationsScorer,
    },
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
    },
    vqsr_variant_type::VariantType,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext, VariantContextBuilder},
    vcf::{VCFFilterHeaderLine, VCFHeader, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_hipparchus::EmpiricalDistribution;
use rupicard_jdk::java::lang::{double, j_str::JStr};
use rupicard_jdk::java::util::formatter::{DoubleFormat, FormatError};
use std::cell::OnceCell;
use std::{
    ffi::OsStr,
    path::{Path, PathBuf},
    process::ExitCode,
};

const SNP_THRESHOLD: &str = "snp-calibration-sensitivity-threshold";
const INDEL_THRESHOLD: &str = "indel-calibration-sensitivity-threshold";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("model-prefix", "", false, false).required(),
    Spec::new("model-backend", "", false, false),
    Spec::new("python-script", "", false, false),
    Spec::new(SNP_THRESHOLD, "", false, false),
    Spec::new(INDEL_THRESHOLD, "", false, false),
    Spec::new("snp-key", "", false, false),
    Spec::new("score-key", "", false, false),
    Spec::new("calibration-sensitivity-key", "", false, false),
    Spec::new("low-score-filter-name", "", false, false),
    Spec::new("double-format", "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("resource", "", false, true).taggable(),
    Spec::new("annotation", "A", false, true).required(),
    Spec::new("mode", "", false, true),
    Spec::new("ignore-filter", "", false, true),
    Spec::new("ignore-all-filters", "", true, false),
    Spec::new("do-not-trust-all-polymorphic", "", true, false),
    Spec::new("resource-matching-strategy", "", false, false),
    Spec::new("omit-alleles-in-hdf5", "", true, false),
    Spec::new("do-not-gzip-vcf-output", "", true, false),
];

fn warn(message: impl std::fmt::Display) {
    if crate::command_line_program_native::warnEnabled() {
        eprintln!("WARN  ScoreVariantAnnotations - {message}");
    }
}
fn bad(message: impl std::fmt::Display) -> Failure {
    user(format!("Bad input: {message}"))
}
fn illegal(message: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", message)
}
fn threshold(args: &ParsedArguments<'_>, name: &str) -> HtsResult<Option<f64>> {
    let Some(value) = args.get(name) else {
        return Ok(None);
    };
    if value == "null" {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: null. allowed range [0.0, 1.0]."),
        ));
    }
    let n=double::parseDouble(&JStr::from(value)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {value}. Failure constructing 'Double' from the string '{value}'.")))?;
    if n < 0.0 || n > 1.0 {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: {value}. allowed range [0.0, 1.0]."),
        ));
    }
    Ok(Some(n))
}
struct ScoreVariantAnnotations<'a> {
    modelPrefix: &'a str,
    modelBackend: Backend,
    thresholds: [Option<f64>; 2],
    snpKey: Option<&'a str>,
    scoreKey: &'a str,
    calibrationSensitivityKey: &'a str,
    lowScoreFilterName: &'a str,
    doubleFormat: &'a str,
    parsedFormat: OnceCell<Result<DoubleFormat<'a>, FormatError>>,
}
struct Model {
    scorer: Option<Scorer>,
    converter: Option<EmpiricalDistribution>,
}
impl<'a> ScoreVariantAnnotations<'a> {
    fn new(a: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let modelBackend = match a.get("model-backend").unwrap_or("PYTHON_IFOREST") {
            "null" => Backend::PYTHON_IFOREST,
            "PYTHON_IFOREST" => Backend::PYTHON_IFOREST,
            "PYTHON_SCRIPT" => Backend::PYTHON_SCRIPT,
            "JAVA_BGMM" => Backend::JAVA_BGMM,
            x => {
                return Err(badEnum(
                    "model-backend",
                    x,
                    "VariantAnnotationsModelBackend",
                    "JAVA_BGMM, PYTHON_IFOREST, PYTHON_SCRIPT",
                ))
            }
        };
        Ok(Self {
            modelPrefix: a.get("model-prefix").unwrap(),
            modelBackend,
            thresholds: [threshold(a, SNP_THRESHOLD)?, threshold(a, INDEL_THRESHOLD)?],
            snpKey: if a.has("snp-key") {
                a.get("snp-key").filter(|v| *v != "null")
            } else {
                Some("snp")
            },
            scoreKey: a.get("score-key").unwrap_or("SCORE"),
            calibrationSensitivityKey: a
                .get("calibration-sensitivity-key")
                .unwrap_or("CALIBRATION_SENSITIVITY"),
            lowScoreFilterName: a.get("low-score-filter-name").unwrap_or("LOW_SCORE"),
            parsedFormat: OnceCell::new(),
            doubleFormat: a.get("double-format").unwrap_or("%.4f"),
        })
    }
    fn constructVCFHeader(
        &self,
        args: &ParsedArguments<'_>,
        source: &VariantWalkerBase,
        labels: &[String],
    ) -> HtsResult<VCFHeader> {
        let input = source.getHeaderForVariants();
        let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
        if self.scoreKey == "null" {
            return Err(illegal("Invalid VCFCompoundHeaderLine: key=INFO name=null type=Float desc=Score according to the model applied by ScoreVariantAnnotations lineType=INFO"));
        }
        if self.calibrationSensitivityKey == "null" {
            return Err(illegal(format!("Invalid VCFCompoundHeaderLine: key=INFO name=null type=Float desc=Calibration sensitivity corresponding to the value of {} lineType=INFO",self.scoreKey)));
        }
        if self.lowScoreFilterName == "null" {
            return Err(illegal("Invalid VCFSimpleHeaderLine: key=FILTER name=null"));
        }
        lines.push(
            VCFInfoHeaderLine::new(
                self.scoreKey,
                1,
                VCFHeaderLineType::Float,
                "Score according to the model applied by ScoreVariantAnnotations",
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(
            VCFInfoHeaderLine::new(
                self.calibrationSensitivityKey,
                1,
                VCFHeaderLineType::Float,
                &format!(
                    "Calibration sensitivity corresponding to the value of {}",
                    self.scoreKey
                ),
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(
            VCFFilterHeaderLine::new(
                self.lowScoreFilterName,
                "Low score (corresponding to high calibration sensitivity)",
            )
            .map_err(internal)?
            .into(),
        );
        if let Some(key) = self.snpKey {
            lines.push(
                VCFInfoHeaderLine::new(
                    key,
                    0,
                    VCFHeaderLineType::Flag,
                    "This site was considered a SNP during filtering",
                )
                .map_err(internal)?
                .into(),
            );
        }
        for label in labels {
            lines.push(
                VCFInfoHeaderLine::new(
                    label,
                    0,
                    VCFHeaderLineType::Flag,
                    &format!("This site was labeled as {label} according to resources"),
                )
                .map_err(internal)?
                .into(),
            );
        }
        let mut fields = vec![
            ("model-prefix", None),
            ("model-backend", Some("PYTHON_IFOREST")),
            ("python-script", None),
            (SNP_THRESHOLD, None),
            (INDEL_THRESHOLD, None),
            ("snp-key", Some("snp")),
            ("score-key", Some("SCORE")),
            (
                "calibration-sensitivity-key",
                Some("CALIBRATION_SENSITIVITY"),
            ),
            ("low-score-filter-name", Some("LOW_SCORE")),
            ("double-format", Some("%.4f")),
            ("output", None),
            ("resource", None),
            ("annotation", None),
            ("mode", Some("SNP")),
        ];
        if !args.has("mode") {
            fields.push(("mode", Some("INDEL")));
        }
        fields.extend([
            ("ignore-filter", None),
            ("ignore-all-filters", Some("false")),
            ("do-not-trust-all-polymorphic", Some("false")),
            ("resource-matching-strategy", Some("START_POSITION")),
            ("omit-alleles-in-hdf5", Some("false")),
            ("do-not-gzip-vcf-output", Some("false")),
        ]);
        getDefaultToolVCFHeaderLines(&mut lines, args, "ScoreVariantAnnotations", &fields)?;
        VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
            .map_err(internal)
    }
    fn deserializeScorerFromPklFiles(&self, key: &str, script: &Path) -> Option<Scorer> {
        let path = PathBuf::from(format!(
            "{}.{key}{PYTHON_SCORER_PKL_SUFFIX}",
            self.modelPrefix
        ));
        std::fs::File::open(&path)
            .ok()
            .map(|_| Scorer::new(script.to_path_buf(), path))
    }
    fn deserializeScorerFromSerFiles(&self, key: &str) -> HtsResult<Option<Scorer>> {
        use crate::bgmm_variant_annotations_scorer::{
            BGMMVariantAnnotationsScorer, BGMM_SCORER_SER_SUFFIX,
        };
        let path = PathBuf::from(format!(
            "{}.{key}{BGMM_SCORER_SER_SUFFIX}",
            self.modelPrefix
        ));
        if std::fs::File::open(&path).is_err() {
            return Ok(None);
        }
        // GATK 4.7 has no successfully constructible BGMM variant scorer.
        BGMMVariantAnnotationsScorer::deserialize(&path).map(|never| match never {})
    }
    fn readCalibrationScoresAndCreateConverter(
        &self,
        key: &str,
    ) -> HtsResult<Option<EmpiricalDistribution>> {
        let path = PathBuf::from(format!(
            "{}.{key}{CALIBRATION_SCORES_HDF5_SUFFIX}",
            self.modelPrefix
        ));
        if std::fs::File::open(&path).is_err() {
            return Ok(None);
        }
        createScoreToCalibrationSensitivityConverter(&readScores(&path)?).map(Some)
    }
    fn afterOnTraversalStart(
        &self,
        args: &ParsedArguments<'_>,
        modes: &[VariantType],
        temp: &mut TemporaryFiles,
    ) -> HtsResult<[Model; 2]> {
        if self.doubleFormat == "null" {
            return Err(illegal("Null object is not allowed here."));
        }
        if args.get("model-backend") == Some("null") {
            return Err(exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "org.broadinstitute.hellbender.tools.walkers.vqsr.scalable.modeling.VariantAnnotationsModelBackend.ordinal()" because "this.modelBackend" is null"#,
            ));
        }
        let script = args
            .get("python-script")
            .filter(|v| *v != "null")
            .map(Path::new);
        if self.modelBackend != Backend::JAVA_BGMM {
            ScriptExecutor::checkIfRunningInGatkLiteDocker(
                "This tool cannot be run with a Python model in the GATK Lite Docker image.",
            )?;
        }
        if self.modelBackend != Backend::PYTHON_SCRIPT && script.is_some() {
            return Err(illegal(format!(
                "Python script should not be provided when using {:?} backend.",
                self.modelBackend
            )));
        }
        let script = match self.modelBackend {
            Backend::JAVA_BGMM => None,
            Backend::PYTHON_SCRIPT => Some(canReadFile(script)?),
            Backend::PYTHON_IFOREST => {
                let path = temp.writeTempResource(
                    "isolation-forest.",
                    ".py",
                    ISOLATION_FOREST_PYTHON_SCRIPT,
                )?;
                for name in ["argparse", "h5py", "numpy", "sklearn", "dill"] {
                    PythonScriptExecutor::checkPythonEnvironmentForPackage(name)?;
                }
                Some(path)
            }
        };
        let (snp, indel) = if let Some(script) = script.as_deref() {
            (
                self.deserializeScorerFromPklFiles("snp", script),
                self.deserializeScorerFromPklFiles("indel", script),
            )
        } else {
            (
                self.deserializeScorerFromSerFiles("snp")?,
                self.deserializeScorerFromSerFiles("indel")?,
            )
        };
        if snp.is_none() && indel.is_none() {
            return Err(bad(format!("At least one serialized scorer must be present in the model files with the prefix {}.",self.modelPrefix)));
        }
        for (kind, scorer) in [(VariantType::SNP, &snp), (VariantType::INDEL, &indel)] {
            if modes.contains(&kind) && scorer.is_none() {
                return Err(bad(format!("{kind:?}s were indicated for extraction via the mode argument, but no serialized {kind:?} scorer was available in the model files with the prefix.")));
            }
        }
        let models = [
            Model {
                scorer: snp,
                converter: self.readCalibrationScoresAndCreateConverter("snp")?,
            },
            Model {
                scorer: indel,
                converter: self.readCalibrationScoresAndCreateConverter("indel")?,
            },
        ];
        for (i, key, kind) in [(0, SNP_THRESHOLD, "SNP"), (1, INDEL_THRESHOLD, "INDEL")] {
            if models[i].converter.is_none() && self.thresholds[i].is_some() {
                return Err(bad(format!("The {key} argument was specified, but no {kind} calibration scores were provided in the model files with the prefix {}.",self.modelPrefix)));
            }
        }
        Ok(models)
    }
    fn scoreVariantTypeAndSetElementsOfAllScores(
        names: &[String],
        rows: &[Vec<f64>],
        mask: &[bool],
        model: &Model,
        scores: &mut [f64],
        temp: &mut TemporaryFiles,
    ) -> HtsResult<()> {
        if !mask.iter().any(|v| *v) {
            return Ok(());
        }
        let input = temp.path("subset.annot", ".hdf5");
        Data::subsetAnnotationsToTemporaryFile(names, rows, mask, &input)?;
        let output = temp.path("temp", ".scores.hdf5");
        model
            .scorer
            .as_ref()
            .ok_or_else(|| internal("Missing scorer"))?
            .score(&input, &output)?;
        let mut values = readScores(&output)?.into_iter();
        for (score, &pass) in scores.iter_mut().zip(mask) {
            if pass {
                *score = values.next().ok_or_else(no_next)?;
            }
        }
        Ok(())
    }
    fn readAnnotationsAndWriteScoresToHDF5(
        modes: &[VariantType],
        models: &[Model; 2],
        annot: &Path,
        out: &Path,
        temp: &mut TemporaryFiles,
    ) -> HtsResult<Vec<bool>> {
        let file = HDF5File::open(annot).map_err(internal)?;
        let names = Data::readAnnotationNames(&file, annot)?;
        let snp = Data::readLabel(&file, annot, SNP_LABEL)?;
        let rows = Data::readAnnotations(&file, annot)?;
        let mut scores = vec![f64::NAN; rows.len()];
        if modes.contains(&VariantType::SNP) {
            Self::scoreVariantTypeAndSetElementsOfAllScores(
                &names,
                &rows,
                &snp,
                &models[0],
                &mut scores,
                temp,
            )?;
        }
        if modes.contains(&VariantType::INDEL) {
            let indel = snp.iter().map(|x| !*x).collect::<Vec<_>>();
            Self::scoreVariantTypeAndSetElementsOfAllScores(
                &names,
                &rows,
                &indel,
                &models[1],
                &mut scores,
                temp,
            )?;
        }
        writeScores(out, &scores)?;
        Ok(snp)
    }
    fn writeExtractedVariantToVCF(
        &self,
        writer: &mut dyn VariantContextWriter,
        vc: VariantContext,
        metadata: &[crate::labeled_variant_annotations_datum::Metadata],
        scores: &mut impl Iterator<Item = f64>,
        isSnp: &mut impl Iterator<Item = bool>,
        models: &[Model; 2],
        allele_specific: bool,
    ) -> HtsResult<()> {
        let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
        for label in metadata.iter().flat_map(|m| &m.labels) {
            builder.attribute(label.as_str(), true);
        }
        let n = if allele_specific {
            metadata.iter().map(|m| m.altAlleles.len()).sum()
        } else {
            1usize
        };
        // Collections.max and indexOf retain the earliest equal score. Java
        // sorts positive zero after negative zero and all NaNs last.
        let mut score = scores.next().ok_or_else(no_next)?;
        let mut snp = isSnp.next().ok_or_else(no_next)?;
        for _ in 1..n {
            let other = scores.next().ok_or_else(no_next)?;
            let flag = isSnp.next().ok_or_else(no_next)?;
            if !score.is_nan() && (other.is_nan() || other.total_cmp(&score).is_gt()) {
                score = other;
                snp = flag;
            }
        }
        builder.attribute(self.scoreKey, self.formatDouble(score)?);
        if let Some(key) = self.snpKey {
            builder.attribute(key, snp);
        }
        let i = usize::from(!snp);
        if let Some(d) = &models[i].converter {
            let sens = 1.0 - d.cumulativeProbability(score).map_err(internal)?;
            builder.attribute(self.calibrationSensitivityKey, self.formatDouble(sens)?);
            if self.thresholds[i].is_some_and(|cut| sens >= cut) {
                builder.filter(self.lowScoreFilterName).map_err(internal)?;
            }
        }
        writer
            .add(builder.makeOwned().map_err(internal)?)
            .map_err(writerError)
    }
    fn formatDouble(&self, value: f64) -> HtsResult<String> {
        if self.doubleFormat == "%.4f" {
            return Ok(formatFourDecimals(value));
        }
        if self.doubleFormat == "%.8f" {
            return Ok(crate::annotation_utils_native::formatDecimals::<8>(value));
        }
        // Parse on the first value. An empty traversal never calls String.format
        // and must not fail on an unused format string.
        match self.parsedFormat.get_or_init(|| DoubleFormat::parse(self.doubleFormat)) {
            Ok(fmt) => fmt.format(value).map_err(|e| exception(e.class, e.message)),
            Err(e) => Err(exception(e.class, &e.message)),
        }
    }
}
fn no_next() -> Failure {
    exception("java.util.NoSuchElementException", "")
}

fn traverse(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let tool = ScoreVariantAnnotations::new(args)?;
    let prefix = args.get("output").unwrap();
    let mut resources = Vec::new();
    let mut source = VariantWalkerBase::new(args, &mut resources)?;
    let suffix = if enabled(args, "do-not-gzip-vcf-output", false) {
        ".vcf"
    } else {
        ".vcf.gz"
    };
    let output = format!("{prefix}{suffix}");
    let annot = PathBuf::from(format!("{prefix}.annot.hdf5"));
    let scores = PathBuf::from(format!("{prefix}.scores.hdf5"));
    validateOutputFiles(&[annot.as_path(), Path::new(&output)])?;
    let mut walker =
        Walker::onTraversalStart(args, resources, source.getHeaderForVariants(), |msg| {
            warn(msg)
        })?;
    if args.has("mode") && args.values("mode").is_empty() {
        return Err(illegal("Collection is empty"));
    }
    let mut names = args.values("annotation").to_vec();
    names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let mut duplicates = Vec::new();
    names.dedup_by(|b, a| {
        if a != b {
            return false;
        }
        if duplicates.last() != Some(a) {
            duplicates.push(a.clone());
        }
        true
    });
    if !duplicates.is_empty() && crate::command_line_program_native::warnEnabled() {
        eprintln!(
            "WARN  LabeledVariantAnnotationsData - Ignoring duplicate annotations: [{}].",
            duplicates.join(", ")
        );
    }
    let labels = walker.resourceLabels.clone();
    let mut writer = source.createVCFWriterWithClosePolicy(args, &output, true)?;
    let header = tool.constructVCFHeader(args, &source, &labels)?;
    writer.writeHeader(&header).map_err(writerError)?;
    let mut temp = TemporaryFiles::create(args.get("tmp-dir").map(Path::new))?;
    let models = tool.afterOnTraversalStart(args, &walker.modes, &mut temp)?;
    validateOutputFiles(&[scores.as_path()])?;
    let mut data = Data::new(&names, &labels, walker.useASAnnotations);
    source.traverse(|vc| {
        let metadata = walker.extractVariantMetadata(&vc, true)?;
        if !metadata.is_empty() {
            data.add(&vc, metadata)?;
        }
        Ok(())
    })?;
    let (values, flags) = if data.size() > 0 {
        data.writeHDF5(&annot, enabled(args, "omit-alleles-in-hdf5", false))?;
        let flags = ScoreVariantAnnotations::readAnnotationsAndWriteScoresToHDF5(
            &walker.modes,
            &models,
            &annot,
            &scores,
            &mut temp,
        )?;
        (readScores(&scores)?, flags)
    } else {
        warn("Found no input variants for extraction. This may be because the specified genomic region contains no input variants of the requested type(s) or, if extracting training labels, because none of the input variants were contained in the resource VCFs or no resource VCFs were provided. The annotations HDF5 file will not be generated.");
        warn("Found no input variants for scoring. This may be because the specified genomic region contains no input variants of the requested type(s). The scores HDF5 file will not be generated.");
        (Vec::new(), Vec::new())
    };
    let mut values = values.into_iter();
    let mut flags = flags.into_iter();
    source.traverse(|vc| {
        let metadata = walker.extractVariantMetadata(&vc, true)?;
        if metadata.is_empty() {
            writer.add(vc).map_err(writerError)
        } else {
            tool.writeExtractedVariantToVCF(
                writer.as_mut(),
                vc,
                &metadata,
                &mut values,
                &mut flags,
                &models,
                walker.useASAnnotations,
            )
        }
    })?;
    if values.next().is_some() {
        return Err(exception("java.lang.IllegalStateException","Traversals of scores and variants (or alleles, in allele-specific mode) were not correctly synchronized."));
    }
    writer.close().map_err(writerError)?;
    source.close()
}
fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    traverse(args).map_err(|e| {
        if e.0 == 2
            && e.1
                .starts_with("org.broadinstitute.hellbender.exceptions.UserException$")
        {
            if let Some((_, msg)) = e.1.split_once(": ") {
                return user(msg);
            }
        }
        e
    })
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
