//! Stream a fixed public release archive and optionally check its SHA-256.
//! No credentials, arbitrary download URLs or automatic extraction.
#![allow(non_snake_case)]

use crate::{
    bucket_utils_native::bucketPathToPublicHttpUrl,
    command_line_program_native::{infoEnabled, runFileCommandWithSetup, withVerbosity},
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    nio_file_copier_with_progress_meter::NioFileCopierWithProgressMeter,
    nio_file_copier_with_progress_meter_results::NioFileCopierWithProgressMeterResults,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::{
    HttpMethod, HttpRequest, HttpTransport, NativeHttpTransport,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, BufRead, BufReader, Read},
    path::{Path, PathBuf},
    process::ExitCode,
};

const LOGGER: &str = "FuncotatorDataSourceDownloader";
const VALIDATE_INTEGRITY_ARG_LONG_NAME: &str = "validate-integrity";
const SOMATIC_ARG_LONG_NAME: &str = "somatic";
const GERMLINE_ARG_LONG_NAME: &str = "germline";
const OVERWRITE_ARG_LONG_NAME: &str = "overwrite-output-file";
const EXTRACT_AFTER_DOWNLOAD: &str = "extract-after-download";
const HG38_ARG_LONG_NAME: &str = "hg38";
const HG19_ARG_LONG_NAME: &str = "hg19";

// GATK 4.7.0.0 DataSourceUtils release constants. The command selects
// from four known basenames and never forwards a user-supplied URL.
const DATA_SOURCES_BUCKET_PATH: &str = "gs://gcp-public-data--broad-references/funcotator/";
const DATA_SOURCES_NAME_PREFIX: &str = "funcotator_dataSources";
const DS_SOMATIC_NAME_MODIFIER: &str = "s";
const DS_GERMLINE_NAME_MODIFIER: &str = "g";
const DS_EXTENSION: &str = ".tar.gz";
const DS_CHECKSUM_EXTENSION: &str = ".sha256";

fn getDataSourceMaxVersionString(reference: u8) -> String {
    format!("v1.8.hg{reference}.20230908")
}

struct FuncotatorDataSourceDownloader {
    doValidateIntegrity: bool,
    getSomaticDataSources: bool,
    getGermlineDataSources: bool,
    overwriteOutputFile: bool,
    outputFile: Option<PathBuf>,
    extractDataSourcesAfterDownload: bool,
    getHg38Datasources: bool,
    getHg19Datasources: bool,
}

// Only the public, versioned release names constructed below use this adapter.
// The original gs URI stays visible to the copy meter and in diagnostics.
fn openRelease(path: &Path) -> io::Result<(Box<dyn Read + Send>, i64)> {
    let object = path.to_str()
        .filter(|p| p.starts_with(DATA_SOURCES_BUCKET_PATH))
        .ok_or_else(|| io::Error::other("Invalid Funcotator release location"))?;
    let url = bucketPathToPublicHttpUrl(object).map_err(|_| io::Error::other("Invalid object path"))?;
    let response = NativeHttpTransport.execute(HttpRequest::new(HttpMethod::Get, &url))
        .map_err(|e| io::Error::other(e.to_string()))?;
    if response.status != 200 {
        return Err(io::Error::other(format!("HTTP {} {}", response.status, response.reason)));
    }
    let size = response.getHeaderField("Content-Length")
        .and_then(|v| v.parse::<i64>().ok())
        .filter(|&n| n >= 0)
        .ok_or_else(|| io::Error::other("Missing or invalid object length"))?;
    Ok((response.body, size))
}

impl FuncotatorDataSourceDownloader {
    fn fromArguments(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        // Barclay mutexes apply to explicitly set arguments, even a boolean false.
        for (first, second) in [
            (SOMATIC_ARG_LONG_NAME, GERMLINE_ARG_LONG_NAME),
            (HG38_ARG_LONG_NAME, HG19_ARG_LONG_NAME),
        ] {
            if args.has(first) && args.has(second) {
                return Err(Failure(1, format!(
                    "Argument '{first}' cannot be used in conjunction with argument(s) {second}"
                )));
            }
        }
        let enabled = |name| args.get(name) == Some("true");
        Ok(Self {
            doValidateIntegrity: enabled(VALIDATE_INTEGRITY_ARG_LONG_NAME),
            getSomaticDataSources: enabled(SOMATIC_ARG_LONG_NAME),
            getGermlineDataSources: enabled(GERMLINE_ARG_LONG_NAME),
            overwriteOutputFile: enabled(OVERWRITE_ARG_LONG_NAME),
            outputFile: args.get("output").filter(|&name| name != "null").map(PathBuf::from),
            extractDataSourcesAfterDownload: enabled(EXTRACT_AFTER_DOWNLOAD),
            getHg38Datasources: enabled(HG38_ARG_LONG_NAME),
            getHg19Datasources: enabled(HG19_ARG_LONG_NAME),
        })
    }

    fn onStartup(&self) -> HtsResult<()> {
        if !self.getSomaticDataSources && !self.getGermlineDataSources {
            return Err(user("Must select either somatic or germline datasources."));
        }
        if !self.getHg38Datasources && !self.getHg19Datasources {
            return Err(user("Must select either HG19 or HG38 datasources."));
        }
        if self.overwriteOutputFile && infoEnabled() {
            eprintln!("INFO  {LOGGER} - Overwrite ENABLED.  Will overwrite existing data sources download.");
        }
        Ok(())
    }

    fn doWork(&self) -> HtsResult<bool> {
        if self.extractDataSourcesAfterDownload {
            return Err(Failure(69, "Automatic extraction is unavailable. Download the archive without --extract-after-download.".into()));
        }
        if self.outputFile.as_ref().and_then(|p| p.to_str()).is_some_and(|s| s.contains("://")) {
            return Err(Failure(69, "The downloader requires a local output file path.".into()));
        }
        let reference = if self.getHg38Datasources { 38 } else { 19 };
        let (kind, modifier) = if self.getSomaticDataSources {
            ("Somatic", DS_SOMATIC_NAME_MODIFIER)
        } else {
            ("Germline", DS_GERMLINE_NAME_MODIFIER)
        };
        let version = getDataSourceMaxVersionString(reference);
        let base = format!("{DATA_SOURCES_BUCKET_PATH}{DATA_SOURCES_NAME_PREFIX}.{version}{modifier}");
        self.downloadAndValidateDataSources(
            &format!("HG{reference}_{kind}"),
            Path::new(&format!("{base}{DS_EXTENSION}")),
            Path::new(&format!("{base}{DS_CHECKSUM_EXTENSION}")),
        )?;
        Ok(true)
    }

    fn createNioDownloader(&self, dsPath: &Path) -> HtsResult<NioFileCopierWithProgressMeter> {
        let destination = self.getOutputLocation(dsPath);
        NioFileCopierWithProgressMeter::createWithProvider(
            dsPath, openRelease, destination, self.overwriteOutputFile,
        )
    }

    fn downloadAndValidateDataSources(
        &self, dataSourceType: &str, dsPath: &Path, checksumPath: &Path,
    ) -> HtsResult<()> {
        if infoEnabled() {
            eprintln!("INFO  {LOGGER} - {dataSourceType} data sources selected.");
        }
        let mut xerox = self.createNioDownloader(dsPath)?;
        let results = self.downloadDataSources(&mut xerox, checksumPath)?;
        if self.doValidateIntegrity {
            Self::validateIntegrity(&results)?;
        }
        if infoEnabled() {
            eprintln!("INFO  {LOGGER} - IMPORTANT: You must unzip the downloaded data sources prior to using them with Funcotator.");
        }
        Ok(())
    }

    fn downloadDataSources(
        &self, xerox: &mut NioFileCopierWithProgressMeter, checksumPath: &Path,
    ) -> HtsResult<NioFileCopierWithProgressMeterResults> {
        if self.doValidateIntegrity {
            let expected = Self::readSha256SumFromPath(checksumPath)?;
            xerox.setChecksumAlgorithmAndExpectedChecksum("SHA-256", &expected)?;
        }
        xerox.initiateCopy()
    }

    fn validateIntegrity(results: &NioFileCopierWithProgressMeterResults) -> HtsResult<()> {
        if !results.isDestFileValid() {
            return Err(user(format!(
                "ERROR: downloaded data sources are corrupt!  Unexpected checksum: {} != {}",
                results.getChecksum(), results.getExpectedChecksum(),
            )));
        }
        if infoEnabled() {
            eprintln!("INFO  {LOGGER} - Integrity check on downloaded data sources succeeded.");
        }
        Ok(())
    }

    fn readSha256SumFromPath(path: &Path) -> HtsResult<String> {
        if infoEnabled() {
            eprintln!("INFO  {LOGGER} - Collecting expected checksum...");
        }
        let failure = |_| user(format!("Could not read in sha256sum from file: {}", path.display()));
        let (input, _) = openRelease(path).map_err(failure)?;
        let mut line = String::new();
        let mut reader = BufReader::new(input.take(65537));
        let bytes = reader.read_line(&mut line).map_err(failure)?;
        if bytes == 0 {
            return Err(user(format!("Unable to retrieve expected checksum from: {}", path.display())));
        }
        if bytes > 65536 {
            return Err(failure(io::Error::other("Checksum line too long")));
        }
        if infoEnabled() {
            eprintln!("INFO  {LOGGER} - Collection complete!");
        }
        Ok(Self::cleanExpectedSha256SumString(line.split('\r').next().unwrap_or("")))
    }

    fn getOutputLocation<'a>(&'a self, dataSourcesPath: &'a Path) -> &'a Path {
        self.outputFile.as_deref().unwrap_or_else(||
            Path::new(dataSourcesPath.file_name().expect("release has a filename")))
    }

    fn cleanExpectedSha256SumString(line: &str) -> String {
        let clean = line.trim_matches(|c: char| c <= ' ').to_lowercase();
        clean.split([' ', '\t']).next().unwrap_or("").to_owned()
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let flag = |name: &'static str| Spec::new(name, name, true, false);
    let options = [
        flag(VALIDATE_INTEGRITY_ARG_LONG_NAME),
        flag(SOMATIC_ARG_LONG_NAME),
        flag(GERMLINE_ARG_LONG_NAME),
        flag(OVERWRITE_ARG_LONG_NAME),
        Spec::new("output", "O", false, false),
        flag(EXTRACT_AFTER_DOWNLOAD),
        flag(HG38_ARG_LONG_NAME),
        flag(HG19_ARG_LONG_NAME),
    ];
    runFileCommandWithSetup(args, &options, ToolUsage::FuncotatorDataSourceDownloader, None,
        FuncotatorDataSourceDownloader::fromArguments, |args, tool| withVerbosity(args.get("verbosity"), || {
            tool.onStartup()?;
            if args.get("gcs-project-for-requester-pays").is_some_and(|v| !v.is_empty() && v != "null")
                || args.get("gcs-max-retries").is_some_and(|v| v != "20")
            {
                return Err(Failure(69, "Custom GCS retries and requester-pays billing require a GCS provider.".into()));
            }
            let result = tool.doWork()?;
            println!("Tool returned:\n{result}");
            Ok(())
        }))
}
