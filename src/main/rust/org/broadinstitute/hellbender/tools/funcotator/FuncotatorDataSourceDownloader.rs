//! upstream: src/main/java/org/broadinstitute/hellbender/tools/funcotator/FuncotatorDataSourceDownloader.java @ 0cde69e
//! status: partial
//! omitted: doWork and everything it calls (the download and integrity check need the NIO
//!   and byte-stream service of B5); the static data-source paths (computed in Java when
//!   the stock class is initialised)
//!
//! S0a's demonstration command: argument parsing, onStartup's validation, the banner, the
//! end-of-run lines and error handling are native. doWork is not, so the envelope is the
//! invocations that fail before doWork plus --help and --version; any other invocation
//! ends in the unsupported exit (69) after onStartup.

use crate::java::lang::JStr::JStr;
use crate::org::broadinstitute::hellbender::cmdline::CommandLineProgram::{
    Clp, CommandLineProgram, ToolResult,
};
use crate::org::broadinstitute::hellbender::exceptions::UserException;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown};
use crate::rugatk::spi::args::ParsedArgs;
use crate::rugatk::spi::runtime::{Level, RuntimeService};

crate::register_tool!(main);

pub const CLASS_NAME: &str =
    "org.broadinstitute.hellbender.tools.funcotator.FuncotatorDataSourceDownloader";

pub const VALIDATE_INTEGRITY_ARG_LONG_NAME: &str = "validate-integrity";
pub const SOMATIC_ARG_LONG_NAME: &str = "somatic";
pub const GERMLINE_ARG_LONG_NAME: &str = "germline";
pub const OVERWRITE_ARG_LONG_NAME: &str = "overwrite-output-file";
pub const EXTRACT_AFTER_DOWNLOAD: &str = "extract-after-download";
pub const HG38_ARG_LONG_NAME: &str = "hg38";
pub const HG19_ARG_LONG_NAME: &str = "hg19";
pub const TESTING_OVERRIDE_PATH_FOR_DATA_SOURCES_ARG: &str = "testing-override-path-for-datasources";
pub const TESTING_OVERRIDE_PATH_FOR_DATA_SOURCES_SHA256_ARG: &str =
    "testing-override-path-for-datasources-sha256";

/// The command's `@Argument` fields.
#[derive(Debug, Default)]
pub struct FuncotatorDataSourceDownloader {
    doValidateIntegrity: bool,
    getSomaticDataSources: bool,
    getGermlineDataSources: bool,
    overwriteOutputFile: bool,
    extractDataSourcesAfterDownload: bool,
    getHg38Datasources: bool,
    getHg19Datasources: bool,
    testingOverrideDataSourcesPath: Option<JStr>,
    testingOverrideDataSourcesSha256Path: Option<JStr>,
}

fn main() -> Box<dyn CommandLineProgram> {
    Box::new(FuncotatorDataSourceDownloader::default())
}

impl CommandLineProgram for FuncotatorDataSourceDownloader {
    fn bind(&mut self, _clp: &Clp, args: &ParsedArgs) -> JResult<()> {
        self.doValidateIntegrity = args.bool(VALIDATE_INTEGRITY_ARG_LONG_NAME)?;
        self.getSomaticDataSources = args.bool(SOMATIC_ARG_LONG_NAME)?;
        self.getGermlineDataSources = args.bool(GERMLINE_ARG_LONG_NAME)?;
        self.overwriteOutputFile = args.bool(OVERWRITE_ARG_LONG_NAME)?;
        self.extractDataSourcesAfterDownload = args.bool(EXTRACT_AFTER_DOWNLOAD)?;
        self.getHg38Datasources = args.bool(HG38_ARG_LONG_NAME)?;
        self.getHg19Datasources = args.bool(HG19_ARG_LONG_NAME)?;
        self.testingOverrideDataSourcesPath =
            args.string(TESTING_OVERRIDE_PATH_FOR_DATA_SOURCES_ARG)?;
        self.testingOverrideDataSourcesSha256Path =
            args.string(TESTING_OVERRIDE_PATH_FOR_DATA_SOURCES_SHA256_ARG)?;
        Ok(())
    }

    fn onStartup(&mut self, s: &mut Session, _clp: &mut Clp) -> JResult<()> {
        // Make sure the user specified at least one data source to download.
        if !self.getSomaticDataSources
            && !self.getGermlineDataSources
            && self.testingOverrideDataSourcesPath.is_none()
        {
            return Err(s.raise(UserException::new(
                "Must select either somatic or germline datasources.",
            )));
        }
        // Make sure the user specified at least one reference source to download.
        if !self.getHg38Datasources
            && !self.getHg19Datasources
            && self.testingOverrideDataSourcesPath.is_none()
        {
            return Err(s.raise(UserException::new(
                "Must select either HG19 or HG38 datasources.",
            )));
        }
        // Make sure the testing inputs are correct.
        if self.testingOverrideDataSourcesPath.is_none()
            != self.testingOverrideDataSourcesSha256Path.is_none()
        {
            return Err(s.raise(UserException::new(
                "Must specify both a test data sources path and a test data sources sha256sum path.",
            )));
        }
        if self.overwriteOutputFile {
            // The class's own static logger, which has the same name as the instance logger.
            s.log(
                CLASS_NAME,
                Level::Info,
                "Overwrite ENABLED.  Will overwrite existing data sources download.",
            )?;
        }
        Ok(())
    }

    fn doWork(&mut self, _s: &mut Session, _clp: &mut Clp) -> JResult<ToolResult> {
        let _ = (self.doValidateIntegrity, self.extractDataSourcesAfterDownload);
        Err(Thrown::unsupported(
            "FuncotatorDataSourceDownloader.doWork (downloading data sources) is not ported",
        ))
    }
}
