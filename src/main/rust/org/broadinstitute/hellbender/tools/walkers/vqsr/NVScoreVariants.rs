//! NVScoreVariants, GATK 4.7.0.0. Keep its original Python entry point,
//! model files and scorevariants module as a single versioned dependency.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    command_line_program_native::{infoEnabled, withVerbosity},
    failure::{Failure, HtsResult},
    python_executor_base::PythonExecutableName,
    python_script_executor::PythonScriptExecutor,
    queryname_sam::run_cli_with_setup,
    script_executor::ScriptExecutor,
    train_variant_annotations_model::TemporaryFiles,
    variant_annotations_model::absolute,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    ffi::OsStr,
    path::{Path, PathBuf},
    process::ExitCode,
};

pub const NV_SCORE_VARIANTS_PACKAGE: &str = "scorevariants";
pub const NV_SCORE_VARIANTS_SCRIPT: &str = "nvscorevariants.py";
pub const NV_SCORE_VARIANTS_1D_MODEL_FILENAME: &str = "1d_cnn_mix_train_full_bn.pt";
pub const NV_SCORE_VARIANTS_2D_MODEL_FILENAME: &str = "small_2d.pt";
const SCRIPT: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/vqsr/nvscorevariants.py"
));
const NV_SCORE_VARIANTS_1D_MODEL: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/large/nvscorevariants/1d_cnn_mix_train_full_bn.pt"
));
const NV_SCORE_VARIANTS_2D_MODEL: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/large/nvscorevariants/small_2d.pt"
));

const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("variant", "V", false, false).required(),
    Spec::new("reference", "R", false, false).required(),
    Spec::new("input", "I", false, false),
    Spec::new("tensor-type", "", false, false),
    Spec::new("batch-size", "", false, false),
    Spec::new("random-seed", "", false, false),
    Spec::new("tmp-file", "", false, false),
    Spec::new("accelerator", "", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

// This is NVScoreVariants.TensorType. The separate VQSR TensorType
// implements ClpEnum and has different help and error messages.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TensorType {
    reference,
    read_tensor,
}

pub struct NVScoreVariants {
    tensorType: Option<TensorType>,
    batchSize: i32,
    randomSeed: i32,
}

fn absolutePath(path: &Path) -> HtsResult<String> {
    Ok(absolute(path)?.to_string_lossy().into_owned())
}

impl NVScoreVariants {
    fn parseArgs(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let mut parsed = Self {
            tensorType: Some(TensorType::reference),
            batchSize: 64,
            randomSeed: 724,
        };
        // Barclay converts assigned arguments in their command-line order.
        for name in args.names() {
            let Some(value) = args.get(name) else {
                continue;
            };
            match name {
                "tensor-type" => parsed.tensorType = match value {
                    "reference"=>Some(TensorType::reference),
                    "read_tensor"=>Some(TensorType::read_tensor),
                    "null"=>None,
                    _=>return Err(Failure(1,format!("Argument tensor-type has a bad value: {value}. '{value}' is not a valid value for TensorType. Allowed values are Possible values: {{reference, read_tensor}} "))),
                },
                "batch-size"|"random-seed" => {
                    if value=="null"{
                        return Err(Failure(1,format!("Illegal argument value: Argument '{name}' is not a nullable argument type.")));
                    }
                    let n=parseInt(&JStr::from(value)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'.")))?;
                    if name=="batch-size"{parsed.batchSize=n;}else{parsed.randomSeed=n;}
                }
                _ => {}
            }
        }
        if args.get("verbosity") == Some("null") {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        }
        Ok(parsed)
    }

    fn onStartup(&self) -> HtsResult<()> {
        ScriptExecutor::checkIfRunningInGatkLiteDocker("It appears that you are running the GATK Lite docker image. This is a reduced size image which doesn't contain the necessary Python and R libraries for some of the tools. If you need to generate plots or run tools that are based on Python, please use the full GATK docker image.")?;
        PythonScriptExecutor::checkPythonEnvironmentForPackageWithCause(NV_SCORE_VARIANTS_PACKAGE)?;
        Ok(())
    }

    fn extractModelFilesToTempDirectory(temp: &mut TemporaryFiles) -> HtsResult<TemporaryFiles> {
        let first = temp.writeTempResource(
            "1d_cnn_mix_train_full_bn.",
            ".pt",
            NV_SCORE_VARIANTS_1D_MODEL,
        )?;
        let second = temp.writeTempResource("small_2d.", ".pt", NV_SCORE_VARIANTS_2D_MODEL)?;
        // Preserve the order of both writes before moving either file.
        let mut models = TemporaryFiles::createModelDirectory()?;
        temp.moveResource(&first, &mut models, NV_SCORE_VARIANTS_1D_MODEL_FILENAME)?;
        temp.moveResource(&second, &mut models, NV_SCORE_VARIANTS_2D_MODEL_FILENAME)?;
        if infoEnabled() {
            eprintln!(
                "INFO  NVScoreVariants - Extracted models to: {}",
                models.directory().display()
            );
        }
        Ok(models)
    }

    fn doWork(&self, args: &ParsedArguments<'_>, tmp: Option<&Path>) -> HtsResult<i32> {
        let mut python = PythonScriptExecutor::withExecutable(PythonExecutableName::PYTHON3, true)?;
        let mut temp = TemporaryFiles::create(tmp)?;
        let directory = Self::extractModelFilesToTempDirectory(&mut temp)?;
        let tmpFile = match args.get("tmp-file").filter(|v| *v != "null") {
            Some(file) => PathBuf::from(file),
            None => temp.writeTempResource("NVScoreVariants_tmp", ".txt", b"")?,
        };
        let required = |name: &str| -> HtsResult<String> {
            let path = args
                .get(name)
                .ok_or_else(|| internal(format!("Missing argument {name}")))?;
            if path == "null" {
                let field = match name {
                    "output" => "outputVCF",
                    "variant" => "inputVCF",
                    _ => "reference",
                };
                return Err(Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"java.io.File.getAbsolutePath()\" because \"this.{field}\" is null")));
            }
            absolutePath(Path::new(path))
        };
        let output = required("output")?;
        let input = required("variant")?;
        let reference = required("reference")?;
        let tensorType=self.tensorType.ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.vqsr.NVScoreVariants$TensorType.name()\" because \"this.tensorType\" is null".into()))?;
        let mut arguments = vec![
            "--output-file".into(),
            output,
            "--vcf-file".into(),
            input,
            "--ref-file".into(),
            reference,
            "--tensor-type".into(),
            format!("{tensorType:?}"),
            "--batch-size".into(),
            self.batchSize.to_string(),
            "--seed".into(),
            self.randomSeed.to_string(),
            "--tmp-file".into(),
            absolutePath(&tmpFile)?,
            "--model-directory".into(),
            absolutePath(directory.directory())?,
        ];
        let accelerator = args.get("accelerator").unwrap_or("auto");
        if accelerator != "null" {
            arguments.extend(["--accelerator".into(), accelerator.to_owned()]);
        }
        match(tensorType,args.get("input").filter(|v|*v!="null")){
            (TensorType::reference,Some(_))=>return Err(user("Bad input: --input should only be specified when running with --tensor-type read_tensor")),
            (TensorType::read_tensor,None)=>return Err(user("Bad input: Need to specify a BAM file via --input when running with --tensor-type read_tensor")),
            (_,Some(path))=>arguments.extend(["--input-file".into(),absolutePath(Path::new(path))?]),
            (_,None)=>{}
        }
        if infoEnabled() {
            eprintln!("INFO  NVScoreVariants - Running Python NVScoreVariants module with arguments: [{}]",arguments.join(", "));
        }
        let script = temp.writeTempResource("nvscorevariants.", ".py", SCRIPT)?;
        let output = python
            .executeScriptAndGetOutput(&absolutePath(&script)?, &[], &arguments)?
            .ok_or_else(|| internal("No output from NVScoreVariants"))?;
        if output.getExitValue() != 0 {
            eprintln!(
                "ERROR NVScoreVariants - Error running NVScoreVariants Python command:\n{}",
                output.getStatusSummary(true)
            );
        }
        // CommandLineProgram returns the child status as the tool result.
        // A Python failure is not a JVM process exit or a GATK exception.
        Ok(output.getExitValue())
    }
}
fn execute(args: &ParsedArguments<'_>, tmp: Option<&Path>, tool: NVScoreVariants) -> HtsResult<()> {
    withVerbosity(args.get("verbosity"), || {
        tool.onStartup()?;
        let result = tool.doWork(args, tmp)?;
        println!("Tool returned:\n{result}");
        Ok(())
    })
    .map_err(|error: Failure| {
        if error.0 == 2
            && error
                .1
                .starts_with("org.broadinstitute.hellbender.exceptions.UserException$")
        {
            if let Some((_, message)) = error.1.split_once(": ") {
                return user(message);
            }
        }
        error
    })
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    // An explicitly cleared --tmp-dir denotes the launcher's default.
    // Preserve duplicate-option validation by passing duplicates through.
    let mut positions = args.iter().enumerate().filter(|(_, x)| {
        let s = x.as_ref();
        s == "--tmp-dir"
            || s == "-tmp-dir"
            || s.to_str()
                .is_some_and(|s| s.starts_with("--tmp-dir=") || s.starts_with("-tmp-dir="))
    });
    if let Some((index, token)) = positions.next() {
        let s = token.as_ref();
        let len = if s == "--tmp-dir=null" || s == "-tmp-dir=null" {
            1
        } else if (s == "--tmp-dir" || s == "-tmp-dir")
            && args.get(index + 1).is_some_and(|x| x.as_ref() == "null")
        {
            2
        } else {
            0
        };
        if len != 0 && positions.next().is_none() {
            let filtered: Vec<&OsStr> = args
                .iter()
                .enumerate()
                .filter_map(|(i, x)| (!(index..index + len).contains(&i)).then_some(x.as_ref()))
                .collect();
            return run_cli_with_setup(
                &filtered,
                FIELDS,
                crate::gkl_bgzf::Level::Launcher,
                NVScoreVariants::parseArgs,
                execute,
            );
        }
    }
    run_cli_with_setup(
        args,
        FIELDS,
        crate::gkl_bgzf::Level::Launcher,
        NVScoreVariants::parseArgs,
        execute,
    )
}
