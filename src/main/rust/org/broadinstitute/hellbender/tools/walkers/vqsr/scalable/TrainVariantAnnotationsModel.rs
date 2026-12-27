//! TrainVariantAnnotationsModel, GATK 4.7.0.0.
//! The two resources embedded below are the unchanged Python entry point and
//! default configuration from the corresponding upstream src/main/resources.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::{infoEnabled, warnEnabled, withVerbosity},
    failure::{Failure, HtsResult},
    hdf5_file::HDF5File,
    labeled_variant_annotations_data::{
        LabeledVariantAnnotationsData as Data, CALIBRATION_LABEL, SNP_LABEL, TRAINING_LABEL,
    },
    python_script_executor::PythonScriptExecutor,
    python_variant_annotations_model::PythonVariantAnnotationsModel,
    python_variant_annotations_scorer::{PythonVariantAnnotationsScorer, PYTHON_SCORER_PKL_SUFFIX},
    queryname_sam::{exception, run_cli_with_temp},
    script_executor::ScriptExecutor,
    variant_annotations_model::{absolute, VariantAnnotationsModel},
    variant_annotations_model_backend::VariantAnnotationsModelBackend as Backend,
    variant_annotations_scorer::VariantAnnotationsScorer,
    variant_walker::native::user,
    variant_walker_base_native::internal,
    vqsr_variant_type::VariantType,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    fs::{self, File},
    io,
    path::{Path, PathBuf},
    process::ExitCode,
};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("annotations-hdf5", "", false, false).required(),
    Spec::new("unlabeled-annotations-hdf5", "", false, false),
    Spec::new("model-backend", "", false, false),
    Spec::new("python-script", "", false, false),
    Spec::new("hyperparameters-json", "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("mode", "", false, true),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];
pub(crate) const ISOLATION_FOREST_PYTHON_SCRIPT:&[u8]=include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/isolation-forest.py"));
const ISOLATION_FOREST_HYPERPARAMETERS_JSON:&[u8]=include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"),"/src/main/resources/org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/isolation-forest-hyperparameters.json"));
const TRAINING_SCORES_HDF5_SUFFIX: &str = ".trainingScores.hdf5";
const UNLABELED_SCORES_HDF5_SUFFIX: &str = ".unlabeledScores.hdf5";
pub(crate) const CALIBRATION_SCORES_HDF5_SUFFIX: &str = ".calibrationScores.hdf5";
fn info(msg: impl std::fmt::Display) {
    if infoEnabled() {
        eprintln!("INFO  TrainVariantAnnotationsModel - {msg}");
    }
}
fn warn(msg: impl std::fmt::Display) {
    if warnEnabled() {
        eprintln!("WARN  TrainVariantAnnotationsModel - {msg}");
    }
}
#[track_caller]
fn illegal(msg: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", msg)
}
pub(crate) fn badEnum(name: &str, value: &str, kind: &str, allowed: &str) -> Failure {
    Failure(1,format!("Argument {name} has a bad value: {value}. '{value}' is not a valid value for {kind}. Allowed values are Possible values: {{{allowed}}} "))
}
pub(crate) fn canReadFile(path: Option<&Path>) -> HtsResult<PathBuf> {
    let path = absolute(path.ok_or_else(|| illegal("Unexpected null file reference."))?)?;
    let reason = if !path.exists() {
        "The input file does not exist."
    } else if !path.is_file() {
        "The input file is not a regular file"
    } else if File::open(&path).is_err() {
        "The input file cannot be read.  Check the permissions."
    } else {
        return Ok(path);
    };
    Err(user(format!(
        "Couldn't read file {}. Error was: {reason}",
        path.display()
    )))
}

/// Each command owns its temporary annotation matrices and resources.
/// It is removed on every return, including failures from the Python backend.
pub(crate) struct TemporaryFiles {
    directory: PathBuf,
    files: Vec<PathBuf>,
}
impl Drop for TemporaryFiles {
    fn drop(&mut self) {
        for path in &self.files {
            let _ = fs::remove_file(path);
        }
        let _ = fs::remove_dir(&self.directory);
    }
}
impl TemporaryFiles {
    pub(crate) fn create(tmp: Option<&Path>) -> HtsResult<Self> {
        Self::createTempDirectory(tmp, |id| format!("gatk-annotation-{}-{id}", std::process::id()))
    }

    pub(crate) fn createModelDirectory() -> HtsResult<Self> {
        Self::createTempDirectory(None, |id| {
            let nonce = ((std::process::id() as u64) << 32) | id;
            format!("NVScoreVariants_models{nonce}")
        })
    }

    pub(crate) fn createTempDirectory(
        tmp: Option<&Path>,
        name: impl Fn(u64) -> String,
    ) -> HtsResult<Self> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static SEQUENCE: AtomicU64 = AtomicU64::new(0);
        // OpenJDK on Linux defaults java.io.tmpdir to /tmp even when the
        // Python runtime is configured with a separate TMPDIR.
        #[cfg(target_os = "linux")]
        let root = tmp.unwrap_or_else(|| Path::new("/tmp")).to_owned();
        #[cfg(not(target_os = "linux"))]
        let root = tmp
            .map(Path::to_path_buf)
            .unwrap_or_else(std::env::temp_dir);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        for _ in 0..1000 {
            let directory = root.join(name(SEQUENCE.fetch_add(1, Ordering::Relaxed)));
            match builder.create(&directory) {
                Ok(()) => {
                    return Ok(Self {
                        directory,
                        files: Vec::new(),
                    })
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(internal(e)),
            }
        }
        Err(internal("Could not create annotation temporary directory"))
    }
    pub(crate) fn path(&mut self, prefix: &str, suffix: &str) -> PathBuf {
        let path = self.directory.join(format!(
            "{prefix}{}{}{}",
            std::process::id(),
            self.files.len(),
            suffix
        ));
        self.files.push(path.clone());
        path
    }
    /// Files.createTempDirectory uses the JVM's cached startup temporary
    /// root even when File.createTempFile has been redirected by --tmp-dir.
    /// Keep rename semantics across mounts, including the EXDEV failure.
    pub(crate) fn moveResource(
        &mut self,
        source: &Path,
        directory: &mut Self,
        name: &str,
    ) -> HtsResult<()> {
        if Path::new(name).file_name() != Some(OsStr::new(name)) {
            return Err(internal("Expected a resource basename"));
        }
        let index = self.files.iter().position(|p| p == source)
            .ok_or_else(|| internal("Unknown temporary resource"))?;
        let target = directory.directory.join(name);
        if fs::rename(source, &target).is_err() {
            return Err(user(format!(
                "Error moving {} to {}",
                absolute(source)?.display(),
                absolute(&directory.directory)?.display()
            )));
        }
        self.files.swap_remove(index);
        directory.files.push(target);
        Ok(())
    }

    pub(crate) fn directory(&self) -> &Path {
        &self.directory
    }

    pub(crate) fn writeTempResource(
        &mut self,
        prefix: &str,
        suffix: &str,
        bytes: &[u8],
    ) -> HtsResult<PathBuf> {
        // The original Python backend records its script filename in the
        // pickle. Materialize it directly under java.io.tmpdir, with
        // exclusive creation instead of an extra directory in the filename.
        use std::io::Write;
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let root = self
            .directory
            .parent()
            .ok_or_else(|| internal("Temporary directory has no parent"))?;
        let mut options = fs::OpenOptions::new();
        options.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        for _ in 0..1000 {
            let nonce = ((std::process::id() as u64) << 32) | NEXT.fetch_add(1, Ordering::Relaxed);
            let path = root.join(format!("{prefix}{nonce}{suffix}"));
            match options.open(&path) {
                Ok(mut file) => {
                    self.files.push(path.clone());
                    file.write_all(bytes).map_err(internal)?;
                    return Ok(path);
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(internal(e)),
            }
        }
        Err(internal("Could not create temporary annotation resource"))
    }
}
struct TrainVariantAnnotationsModel {
    variantTypes: Vec<VariantType>,
    inputAnnotationsFile: PathBuf,
    inputUnlabeledAnnotationsFile: Option<PathBuf>,
    modelBackend: Backend,
    pythonScriptFile: Option<PathBuf>,
    hyperparametersJSONFile: PathBuf,
    outputPrefix: String,
    temp: TemporaryFiles,
}
impl TrainVariantAnnotationsModel {
    fn validateArgumentsAndSetModes(
        a: &ParsedArguments<'_>,
        tmp: Option<&Path>,
    ) -> HtsResult<Self> {
        let modelBackend = match a.get("model-backend").unwrap_or("PYTHON_IFOREST") {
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
        let mut variantTypes = Vec::new();
        for name in a.values("mode") {
            let kind = match name.as_str() {
                "SNP" => VariantType::SNP,
                "INDEL" => VariantType::INDEL,
                v => return Err(badEnum("mode", v, "VariantType", "SNP, INDEL")),
            };
            if !variantTypes.contains(&kind) {
                variantTypes.push(kind);
            }
        }
        if !a.has("mode") {
            variantTypes.extend([VariantType::SNP, VariantType::INDEL]);
        }
        let inputAnnotationsFile = canReadFile(a.get("annotations-hdf5").map(Path::new))?;
        let inputUnlabeledAnnotationsFile = a
            .get("unlabeled-annotations-hdf5")
            .map(|p| canReadFile(Some(Path::new(p))))
            .transpose()?;
        if let Some(other) = &inputUnlabeledAnnotationsFile {
            let names = |path: &Path| {
                Data::readAnnotationNames(&HDF5File::open(path).map_err(internal)?, path)
            };
            if names(&inputAnnotationsFile)? != names(other)? {
                return Err(illegal(
                    "Annotation names must be identical for positive and unlabeled annotations.",
                ));
            }
        }
        let script = a.get("python-script").map(Path::new);
        let json = a.get("hyperparameters-json").map(Path::new);
        if modelBackend != Backend::JAVA_BGMM {
            ScriptExecutor::checkIfRunningInGatkLiteDocker(
                "This tool cannot be run with a Python model in the GATK Lite Docker image.",
            )?;
        }
        if modelBackend != Backend::PYTHON_SCRIPT && script.is_some() {
            return Err(illegal(format!(
                "Python script should not be provided when using {modelBackend:?} backend."
            )));
        }
        let mut temp = TemporaryFiles::create(tmp)?;
        let (pythonScriptFile, hyperparametersJSONFile) = match modelBackend {
            Backend::JAVA_BGMM => (None, canReadFile(json)?),
            Backend::PYTHON_SCRIPT => {
                if json.is_none() {
                    return Err(illegal(
                        "Hyperparameters JSON must be provided when using PYTHON_SCRIPT backend.",
                    ));
                }
                (Some(canReadFile(script)?), canReadFile(json)?)
            }
            Backend::PYTHON_IFOREST => {
                let py = temp.writeTempResource(
                    "isolation-forest.",
                    ".py",
                    ISOLATION_FOREST_PYTHON_SCRIPT,
                )?;
                let hp = match json {
                    Some(p) => canReadFile(Some(p))?,
                    None => temp.writeTempResource(
                        "isolation-forest-hyperparameters.",
                        ".json",
                        ISOLATION_FOREST_HYPERPARAMETERS_JSON,
                    )?,
                };
                for package in ["argparse", "h5py", "numpy", "sklearn", "dill"] {
                    PythonScriptExecutor::checkPythonEnvironmentForPackage(package)?;
                }
                (Some(py), hp)
            }
        };
        info(format!("Running in {modelBackend:?} mode..."));
        Ok(Self {
            variantTypes,
            inputAnnotationsFile,
            inputUnlabeledAnnotationsFile,
            modelBackend,
            pythonScriptFile,
            hyperparametersJSONFile,
            outputPrefix: a.get("output").unwrap_or_default().to_owned(),
            temp,
        })
    }

    fn doWork(mut self) -> HtsResult<()> {
        info("Starting training...");
        // VariantType.values imposes a stable order even for reversed/repeated --mode.
        for kind in [VariantType::SNP, VariantType::INDEL] {
            if self.variantTypes.contains(&kind) {
                self.doModelingWorkForVariantType(kind)?;
            }
        }
        info("TrainVariantAnnotationsModel complete.");
        Ok(())
    }
    fn doModelingWorkForVariantType(&mut self, variantType: VariantType) -> HtsResult<()> {
        let input = &self.inputAnnotationsFile;
        let file = HDF5File::open(input).map_err(internal)?;
        let names = Data::readAnnotationNames(&file, input)?;
        let annotations = Data::readAnnotations(&file, input)?;
        let isTraining = Data::readLabel(&file, input, TRAINING_LABEL)?;
        let isCalibration = Data::readLabel(&file, input, CALIBRATION_LABEL)?;
        let isSNP = Data::readLabel(&file, input, SNP_LABEL)?;
        drop(file);
        let isType = |x: bool| x == (variantType == VariantType::SNP);
        let labeled = |flags: &[bool]| {
            flags
                .iter()
                .zip(&isSNP)
                .map(|(&a, &b)| a && isType(b))
                .collect::<Vec<_>>()
        };
        let training = labeled(&isTraining);
        let n = numPassingFilter(&training);
        let kind = match variantType {
            VariantType::SNP => "SNP",
            VariantType::INDEL => "INDEL",
        };
        let prefix = format!("{}.{}", self.outputPrefix, kind.to_ascii_lowercase());
        if n == 0 {
            return Err(user(format!("Bad input: Attempted to train {kind} model, but no suitable training sites were found in the provided annotations.")));
        }
        info(format!(
            "Training {kind} model with {n} training sites x {} annotations [{}]...",
            names.len(),
            names.join(", ")
        ));
        let train = self.temp.path("subset.annot", ".hdf5");
        Data::subsetAnnotationsToTemporaryFile(&names, &annotations, &training, &train)?;
        let unlabeled = if let Some(path) = self.inputUnlabeledAnnotationsFile.as_deref() {
            let file = HDF5File::open(path).map_err(internal)?;
            let matrix = Data::readAnnotations(&file, path)?;
            let mask = Data::readLabel(&file, path, SNP_LABEL)?
                .into_iter()
                .map(isType)
                .collect::<Vec<_>>();
            let num = numPassingFilter(&mask);
            if num == 0 {
                return Err(user(format!("Bad input: Attempted to train {kind} model, but no suitable unlabeled sites were found in the provided annotations.")));
            }
            info(format!(
                "Training {kind} model with {num} unlabeled sites x {} annotations [{}]...",
                names.len(),
                names.join(", ")
            ));
            let dest = self.temp.path("subset.annot", ".hdf5");
            Data::subsetAnnotationsToTemporaryFile(&names, &matrix, &mask, &dest)?;
            Some((dest, num))
        } else {
            None
        };
        self.trainAndSerializeModel(
            &train,
            unlabeled.as_ref().map(|(p, _)| p.as_path()),
            &prefix,
        )?;
        info(format!(
            "{kind} model trained and serialized with output prefix \"{prefix}\"."
        ));
        info(format!("Scoring {n} {kind} training sites..."));
        let file = self.score(&train, &prefix, TRAINING_SCORES_HDF5_SUFFIX)?;
        info(format!(
            "{kind} training scores written to {}.",
            file.display()
        ));
        let calibration = labeled(&isCalibration);
        let ncal = numPassingFilter(&calibration);
        if ncal > 0 {
            info(format!("Scoring {ncal} {kind} calibration sites..."));
            let path = self.temp.path("subset.annot", ".hdf5");
            Data::subsetAnnotationsToTemporaryFile(&names, &annotations, &calibration, &path)?;
            let file = self.score(&path, &prefix, CALIBRATION_SCORES_HDF5_SUFFIX)?;
            info(format!(
                "{kind} calibration scores written to {}.",
                file.display()
            ));
        } else {
            warn(format!("No {kind} calibration sites were available."));
        }
        if let Some((path, num)) = unlabeled {
            info(format!("Scoring {num} {kind} unlabeled sites..."));
            let file = self.score(&path, &prefix, UNLABELED_SCORES_HDF5_SUFFIX)?;
            info(format!(
                "{kind} unlabeled scores written to {}.",
                file.display()
            ));
        }
        Ok(())
    }
    fn trainAndSerializeModel(
        &self,
        training: &Path,
        unlabeled: Option<&Path>,
        prefix: &str,
    ) -> HtsResult<()> {
        readAndValidateAnnotations(training, prefix)?;
        if let Some(path) = unlabeled {
            readAndValidateAnnotations(path, prefix)?;
        }
        // GATK 4.7.0.0's BGMM constructor itself throws before training.
        if self.modelBackend == Backend::JAVA_BGMM {
            return crate::bgmm_variant_annotations_model::BGMMVariantAnnotationsModel::new(
                &self.hyperparametersJSONFile,
            )
            .map(|never| match never {});
        }
        let script = self
            .pythonScriptFile
            .as_ref()
            .ok_or_else(|| illegal("Unexpected null file reference."))?;
        PythonVariantAnnotationsModel::new(script.clone(), self.hyperparametersJSONFile.clone())
            .trainAndSerialize(training, unlabeled, prefix)
    }
    fn score(&self, annotations: &Path, prefix: &str, suffix: &str) -> HtsResult<PathBuf> {
        let script = self
            .pythonScriptFile
            .as_ref()
            .ok_or_else(|| illegal("Unexpected null file reference."))?;
        let scorer = PythonVariantAnnotationsScorer::new(
            script.clone(),
            PathBuf::from(format!("{prefix}{PYTHON_SCORER_PKL_SUFFIX}")),
        );
        let out = PathBuf::from(format!("{prefix}{suffix}"));
        scorer.score(annotations, &out)?;
        absolute(&out)
    }
}
fn numPassingFilter(flags: &[bool]) -> usize {
    flags.iter().filter(|v| **v).count()
}

fn readAndValidateAnnotations(path: &Path, prefix: &str) -> HtsResult<()> {
    let file = HDF5File::open(path).map_err(internal)?;
    let names = Data::readAnnotationNames(&file, path)?;
    let rows = Data::readAnnotations(&file, path)?;
    if names.is_empty() {
        return Err(illegal("Number of annotation names must be positive."));
    }
    if rows.is_empty() {
        return Err(illegal("Number of data points must be positive."));
    }
    if rows.iter().any(|r| r.len() != names.len()) {
        return Err(illegal(
            "Number of annotation names must match the number of features in the annotation data.",
        ));
    }
    let mut missing = Vec::new();
    let mut column = Vec::with_capacity(rows.len());
    for (col, name) in names.iter().enumerate() {
        column.clear();
        column.extend(rows.iter().map(|r| r[col]));
        if commons_math::inference::Variance::evaluate(&column) == 0. {
            warn(format!("All values of the annotation {name} are identical in the training data for the {prefix} model."));
        }
        if column.iter().all(|x| x.is_nan()) {
            missing.push(name.as_str());
        }
    }
    if missing.is_empty() {
        Ok(())
    } else {
        Err(user(format!("Bad input: All values of the following annotations are missing in the training data for the {prefix} model: [{}]. Consider repeating the extraction step without specifying these annotations. ",missing.join(", "))))
    }
}
fn execute(args: &ParsedArguments<'_>, tmp: Option<&Path>) -> HtsResult<()> {
    withVerbosity(args.get("verbosity"), || {
        TrainVariantAnnotationsModel::validateArgumentsAndSetModes(args, tmp)?.doWork()
    })
    .map_err(|e| {
        if e.0 == 2
            && e.1
                .starts_with("org.broadinstitute.hellbender.exceptions.UserException$")
        {
            if let Some((_, message)) = e.1.split_once(": ") {
                return user(message);
            }
        }
        e
    })
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_temp(args, FIELDS, crate::gkl_bgzf::Level::Launcher, execute)
}
