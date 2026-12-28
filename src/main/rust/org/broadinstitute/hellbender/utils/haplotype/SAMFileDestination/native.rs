//! Local, coordinate-sorted output of HaplotypeBAMWriter.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
    haplotype_bam_destination_native::{HaplotypeBAMDestination, HaplotypeReadSink},
    haplotype_bam_writer_native::{
        HaplotypeBAMWriter, WriterType, DEFAULT_HAPLOTYPE_READ_GROUP_ID,
    },
    queryname_sam::{exception, sam_error, writer_error},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{FactorySAMFileWriter, SAMFileHeader, SAMFileWriterFactory, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{
    borrow::Cow,
    path::{Path, PathBuf},
    sync::Arc,
};

pub struct SAMFileDestination {
    destination: HaplotypeBAMDestination,
    writerHeader: Arc<SAMFileHeader>,
    samWriter: FactorySAMFileWriter<'static>,
}

/// AssemblyBasedCallerUtils.createBamWriter opens the destination before the
/// delegating HaplotypeBAMWriter constructor checks a nullable writer type.
pub(crate) fn createBamWriter(
    args: &ParsedArguments<'_>,
    writerType: Option<WriterType>,
    sourceHeader: &SAMFileHeader,
) -> HtsResult<Option<HaplotypeBAMWriter<SAMFileDestination>>> {
    let Some(raw) = args.get("bam-output").filter(|s| *s != "null") else {
        return Ok(None);
    };
    let path = getPath(raw)?;
    let config = crate::config_factory_native::getGATKConfig();
    let createIndex = args.get("create-output-bam-index").map_or_else(
        || config.as_ref().is_none_or(|c| c.createOutputBamIndex()),
        |value| value != "false",
    );
    // HC validates the launcher's compression settings before startup and
    // installs its BGZF encoder around the whole traversal, including close.
    let mut factory = SAMFileDestination::factory(
        createIndex,
        args.get("create-output-bam-md5") == Some("true"),
        config.as_ref().is_none_or(|c| c.get("samjdk.use_async_io_write_samtools") == "true"),
    );
    if let Some(tmp) = args.get("tmp-dir") {
        // CommandLineProgram already checked the directory. The sort spill
        // path is java.io.tmpdir, which retains the URI's percent escapes.
        let source = HtsPath::new(tmp).map_err(|e| Failure(2, e.to_string()))?;
        let local = source.toPath().map_err(|e| Failure(2, e.to_string()))?;
        let encoded = HtsPath::new(&local.to_string_lossy())
            .map_err(|e| Failure(2, e.to_string()))?;
        let uri = encoded.getURI();
        factory.setTempDirectory(Some(Path::new(uri.strip_prefix("file://").unwrap_or(uri))));
    }
    let id = (writerType != Some(WriterType::NO_HAPLOTYPES))
        .then_some(DEFAULT_HAPLOTYPE_READ_GROUP_ID);
    let output = SAMFileDestination::open(&path, sourceHeader, id, factory)?;
    let writerType = writerType
        .ok_or_else(|| exception("java.lang.IllegalArgumentException", "type cannot be null"))?;
    Ok(Some(HaplotypeBAMWriter::withDestination(writerType, output)))
}

/// IOUtils.getPath takes a String. Names without a scheme, including
/// percent signs, are literal paths. Only an explicit file URI is decoded.
pub(crate) fn getPath(raw: &str) -> HtsResult<PathBuf> {
    let literal = || {
        let path = raw.trim_end_matches('/');
        PathBuf::from(if path.is_empty() && !raw.is_empty() { "/" } else { path })
    };
    if raw.contains('\0') {
        return Err(exception(
            "java.nio.file.InvalidPathException",
            format!("Nul character not allowed: {raw}"),
        ));
    }
    let parsed = match HtsPath::new(raw) {
        Ok(parsed) => parsed,
        // URI.create rejects malformed schemes. Java retries Paths.get(String).
        Err(e) if e.className() == "java.lang.IllegalArgumentException" => return Ok(literal()),
        Err(e) => return Err(exception(e.className(), e.getMessage())),
    };
    if !parsed.getScheme().eq_ignore_ascii_case("file") {
        // Unknown provider names can be literal local filenames (e.g. a
        // contig and interval). Never redirect a remote output to a local path.
        if raw.contains("://") || ["gs", "http", "https", "hdfs", "s3", "jar", "jrt"]
            .iter().any(|s| parsed.getScheme().eq_ignore_ascii_case(s))
        {
            return Err(Failure(69, format!(
                "Native HaplotypeCaller cannot yet write output with scheme {}",
                parsed.getScheme(),
            )));
        }
        return Ok(literal());
    }
    parsed.toPath().map(Path::to_owned)
        .map_err(|e| exception(e.className(), e.getMessage()))
}

impl SAMFileDestination {
    /// The enclosing tool installs the normal GATK BGZF policy, including
    /// --use-jdk-deflater. This destination never chooses an alternate codec.
    pub fn new(
        outPath: &Path,
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        sourceHeader: &SAMFileHeader,
        haplotypeReadGroupID: Option<&str>,
    ) -> HtsResult<Self> {
        let factory = Self::factory(createBamOutIndex, createBamOutMD5, true);
        Self::open(outPath, sourceHeader, haplotypeReadGroupID, factory)
    }

    fn factory(
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        asynchronous: bool,
    ) -> SAMFileWriterFactory {
        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCompressionLevel(SAMJDK_COMPRESSION_LEVEL)
            .setCreateIndex(createBamOutIndex)
            .setCreateMd5File(createBamOutMD5)
            .setUseAsyncIo(asynchronous);
        factory
    }

    fn open(
        outPath: &Path,
        sourceHeader: &SAMFileHeader,
        haplotypeReadGroupID: Option<&str>,
        factory: SAMFileWriterFactory,
    ) -> HtsResult<Self> {
        let destination = HaplotypeBAMDestination::new(sourceHeader, haplotypeReadGroupID);
        // ReadUtils.createCommonSAMWriterFromFactory receives a null reference
        // for BAM-out, including when HC itself has a reference FASTA.
        if outPath.as_os_str().as_encoded_bytes().ends_with(b".cram") {
            return Err(Failure(
                2,
                "A reference file is required for writing CRAM files".into(),
            ));
        }
        let writerHeader = Arc::new(
            destination
                .getBAMOutputHeader()
                .tryClone()
                .map_err(|e| exception(e.className(), e))?,
        );
        let samWriter = factory
            .makeWriter(writerHeader.clone(), false, outPath, None)
            .map_err(writer_error)?;
        Ok(Self {
            destination,
            writerHeader,
            samWriter,
        })
    }
}

impl HaplotypeReadSink for SAMFileDestination {
    fn destination(&self) -> &HaplotypeBAMDestination {
        &self.destination
    }
    fn add(&mut self, read: Cow<'_, SAMRecord>) -> HtsResult<()> {
        // convertToSAMRecord binds the cloned writer header before enqueue.
        // Validate sequence names on the caller's thread, not at close.
        let mut record = read.into_owned();
        record
            .setHeaderStrict(self.writerHeader.clone())
            .map_err(sam_error)?;
        self.samWriter.addAlignment(record).map_err(writer_error)
    }
    fn close(&mut self) -> HtsResult<()> {
        self.samWriter.close().map_err(writer_error)
    }
}

impl HaplotypeBAMWriter<SAMFileDestination> {
    pub fn new(
        writerType: WriterType,
        outputPath: &Path,
        createBamOutIndex: bool,
        createBamOutMD5: bool,
        sourceHeader: &SAMFileHeader,
    ) -> HtsResult<Self> {
        let id =
            (writerType != WriterType::NO_HAPLOTYPES).then_some(DEFAULT_HAPLOTYPE_READ_GROUP_ID);
        Ok(Self::withDestination(
            writerType,
            SAMFileDestination::new(
                outputPath,
                createBamOutIndex,
                createBamOutMD5,
                sourceHeader,
                id,
            )?,
        ))
    }
}
