//! GATK 4.7.0.0 MummerExecutor. Original platform binaries are supplied separately.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    native_utils::NativeUtils,
    variant_walker::native::user,
};
use std::{
    fs::{self, File},
    io,
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

const MUMMER_X86_64_LINUX_BINARIES_ZIPFILE: &str = "MUMmer-4.0.0rc1_linux_x64_64.zip";
const MUMMER_X86_64_MAC_BINARIES_ZIPFILE: &str = "MUMmer-4.0.0rc1_mac_x64_64.zip";

pub(crate) struct MummerExecutor {
    mummerExecutableDirectory: PathBuf,
}
impl MummerExecutor {
    pub(crate) fn new() -> HtsResult<Self> {
        let archive = Self::selectCorrectMummerDistributionForPlatform()?;
        let directory = std::env::var_os("RUGATK_MUMMER_DIR").map(PathBuf::from)
            .filter(|dir| dir.is_absolute() && ["nucmer","delta-filter","show-snps"].iter().all(|exe| dir.join(exe).is_file()))
            .ok_or_else(|| Failure(69, format!("Set RUGATK_MUMMER_DIR to the absolute directory of the verified GATK 4.7.0.0 {archive} executables.")))?;
        Ok(Self {
            mummerExecutableDirectory: directory,
        })
    }
    fn selectCorrectMummerDistributionForPlatform() -> HtsResult<&'static str> {
        if NativeUtils::runningOnMac() && NativeUtils::runningOn64BitX86Architecture() {
            Ok(MUMMER_X86_64_MAC_BINARIES_ZIPFILE)
        } else if NativeUtils::runningOnLinux() && NativeUtils::runningOn64BitX86Architecture() {
            Ok(MUMMER_X86_64_LINUX_BINARIES_ZIPFILE)
        } else {
            Err(user(format!(
                "Unable to run MUMmer aligner: GATK does not contain a MUMmer distribution for system architecture {} on operating system {}",
                NativeUtils::osArch(),
                NativeUtils::osName()
            )))
        }
    }
    fn getMummerExecutableDirectory(&self) -> &Path {
        &self.mummerExecutableDirectory
    }
    pub(crate) fn executeMummer(
        &self,
        fasta1: &Path,
        fasta2: &Path,
        outputDirectory: &Path,
    ) -> HtsResult<PathBuf> {
        let bin = self.getMummerExecutableDirectory();
        let prefix = outputDirectory.join("deltaFile");
        let delta = prefix.with_extension("delta");
        let filtered = outputDirectory.join("deltaFilterOutput.delta");
        let output = outputDirectory.join("snps_output.snps");
        Self::runShellCommand(
            Command::new(bin.join("nucmer"))
                .args(["--mum", "-p"])
                .arg(&prefix)
                .arg(fasta1)
                .arg(fasta2),
            None,
        )?;
        Self::runShellCommand(
            Command::new(bin.join("delta-filter")).arg("-1").arg(delta),
            Some(&filtered),
        )?;
        Self::runShellCommand(
            Command::new(bin.join("show-snps"))
                .arg("-rlTH")
                .arg(filtered),
            Some(&output),
        )?;
        Ok(output)
    }
    fn runShellCommand(command: &mut Command, stdoutCaptureFile: Option<&Path>) -> HtsResult<()> {
        let error = |e: io::Error| user(format!("Unable to execute MUMmer: {e}"));
        command
            .stdin(Stdio::null())
            .stdout(match stdoutCaptureFile {
                Some(path) => File::create(path).map_err(error)?.into(),
                None => Stdio::null(),
            })
            .stderr(Stdio::null());
        let status = command.status().map_err(error)?;
        if !status.success() {
            return Err(user(format!(
                "Error running {}. Exit with code {}",
                command.get_program().to_string_lossy(),
                status.code().unwrap_or(-1)
            )));
        }
        Ok(())
    }
}

/// One private workspace per traversal, including the FASTA writer's sidecars.
pub(crate) struct Workspace(pub(crate) PathBuf);
impl Workspace {
    pub(crate) fn create(parent: &Path) -> HtsResult<Self> {
        let parent = parent.canonicalize().map_err(user)?;
        for n in 0..256 {
            let dir = parent.join(format!("rugatk-mummer-{}-{n}", std::process::id()));
            let mut options = fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                options.mode(0o700);
            }
            match options.create(&dir) {
                Ok(()) => return Ok(Self(dir)),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(user(e)),
            }
        }
        Err(user(
            "Unable to create a temporary MUMmer execution directory.",
        ))
    }
}
impl Drop for Workspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
