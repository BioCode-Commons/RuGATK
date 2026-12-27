//! SAM defaults used by the GATK PicardCommandLineProgram subclass.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::{
    util::{BlockCompressedOutputStream, BlockCompressedStreamConstants},
    Defaults, SAMFileWriterFactory, SAMFileWriterImpl, SamReaderFactory, ValidationStringency,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};
use std::path::Path;

pub(crate) const VALIDATION_STRINGENCY: Spec<'static> =
    Spec::new("VALIDATION_STRINGENCY", "", false, false);
pub(crate) const COMPRESSION_LEVEL: Spec<'static> =
    Spec::new("COMPRESSION_LEVEL", "", false, false);
pub(crate) const MAX_RECORDS_IN_RAM: Spec<'static> =
    Spec::new("MAX_RECORDS_IN_RAM", "", false, false);
pub(crate) const CREATE_INDEX: Spec<'static> = Spec::new("CREATE_INDEX", "", true, false);
pub(crate) const CREATE_MD5_FILE: Spec<'static> = Spec::new("CREATE_MD5_FILE", "", true, false);
pub(crate) const REFERENCE_SEQUENCE: Spec<'static> = Spec::new("reference", "R", false, false);

pub(crate) struct PicardCommandLineProgram<'a> {
    pub(crate) VALIDATION_STRINGENCY: Option<ValidationStringency>,
    COMPRESSION_LEVEL: i32,
    MAX_RECORDS_IN_RAM: Option<i32>,
    CREATE_INDEX: bool,
    CREATE_MD5_FILE: bool,
    pub(crate) REFERENCE_SEQUENCE: Option<&'a Path>,
}

pub(crate) fn parseInteger(name: &str, value: &str) -> HtsResult<i32> {
    integer::parseInt(&JStr::from(value)).map_err(|_| {
        Failure(1, format!("Argument {name} has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'."))
    })
}

impl<'a> PicardCommandLineProgram<'a> {
    pub(crate) fn parseArgs(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let stringency = args.get(VALIDATION_STRINGENCY.name)
            .unwrap_or(ValidationStringency::DEFAULT_STRINGENCY.name());
        let validation = (stringency != "null").then(|| ValidationStringency::valueOf(stringency)).transpose().map_err(|_| {
            Failure(1, format!("Argument VALIDATION_STRINGENCY has a bad value: {stringency}. '{stringency}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "))
        })?;
        let compression = match args.get(COMPRESSION_LEVEL.name) {
            Some("null") => return Err(Failure(1, "Illegal argument value: Argument 'COMPRESSION_LEVEL' is not a nullable argument type.".into())),
            Some(s) => parseInteger(COMPRESSION_LEVEL.name, s)?,
            None => BlockCompressedStreamConstants::DEFAULT_COMPRESSION_LEVEL,
        };
        let records = match args.get(MAX_RECORDS_IN_RAM.name) {
            Some("null") => None,
            Some(s) => Some(parseInteger(MAX_RECORDS_IN_RAM.name, s)?),
            None => Some(SAMFileWriterImpl::getDefaultMaxRecordsInRam()),
        };
        Ok(Self {
            VALIDATION_STRINGENCY: validation,
            COMPRESSION_LEVEL: compression,
            MAX_RECORDS_IN_RAM: records,
            CREATE_INDEX: args.get(CREATE_INDEX.name).map_or(Defaults::CREATE_INDEX, |s| s == "true"),
            CREATE_MD5_FILE: args.get(CREATE_MD5_FILE.name).map_or(Defaults::CREATE_MD5, |s| s == "true"),
            REFERENCE_SEQUENCE: args.get(REFERENCE_SEQUENCE.name)
                .filter(|&s| s != "null")
                .map(Path::new),
        })
    }

    pub(crate) fn instanceMain<T>(
        self,
        instanceMainPostParseArgs: impl FnOnce(Self) -> HtsResult<T>,
    ) -> HtsResult<T> {
        // Apply the same defaults in the same order as the GATK entry point.
        if let Some(policy) = self.VALIDATION_STRINGENCY {
            SamReaderFactory::setDefaultValidationStringency(policy);
        }
        BlockCompressedOutputStream::setDefaultCompressionLevel(self.COMPRESSION_LEVEL)
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
        if let Some(n) = self.MAX_RECORDS_IN_RAM {
            SAMFileWriterImpl::setDefaultMaxRecordsInRam(n);
        }
        if self.CREATE_INDEX {
            SAMFileWriterFactory::setDefaultCreateIndexWhileWriting(true);
        }
        SAMFileWriterFactory::setDefaultCreateMd5File(self.CREATE_MD5_FILE);
        instanceMainPostParseArgs(self)
    }
}
