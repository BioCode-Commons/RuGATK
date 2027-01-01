//! Replace the header using Picard's distinct BAM and record-copy paths.
use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, check_output_alias};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SAMFileHeader, SamReader, SamReaderFactory, SamReaderType,
    ValidationStringency,
    cram::{build::CramIO, io::InputStreamUtils, structure::Container},
};
use std::{fs::File, io::BufReader, path::Path, sync::Arc};

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplaceSamHeader;

#[allow(non_snake_case)]
impl ReplaceSamHeader {
    pub fn doWork(input: &str, source: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::reheader::<false>(input, source, output, io)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }
    #[doc(hidden)]
    pub fn doWorkWithNullLog(
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        Self::reheader::<true>(input, source, output, io)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }
    fn reheader<const NULL_LOG: bool>(
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        check_files(&[input, source], Some(output))?;
        let block_copy = BamFileIoUtils::isBamFile(Some(Path::new(input)));
        if io.md5 {
            let digest = format!("{output}.md5");
            if block_copy {
                check_output_alias(&[input, source], &digest)?;
            } else {
                check_files(&[input, source], Some(&digest))?;
            }
        }
        let header = Self::getHeaderFromFile(source, io)?;
        if block_copy {
            if io.index {
                check_output_alias(&[input, source], &format!("{output}.bai"))?;
            }
            Self::blockCopyReheader::<NULL_LOG>(input, output, io, &header)
        } else {
            io.check(input, output)?;
            Self::standardReheader::<NULL_LOG>(input, output, io, header)
        }
    }
    fn standardReheader<const NULL_LOG: bool>(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        header: SAMFileHeader,
    ) -> NativeResult<()> {
        let mut config = io.clone();
        config.policy = "SILENT".into();
        let mut reader = config.reader(input)?;
        let order = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .getSortOrder();
        if order != header.getSortOrder() {
            return Err(format!(
                "Sort orders of INPUT ({order}) and HEADER ({}) do not agree.",
                header.getSortOrder()
            )
            .into());
        }
        let header = Arc::new(header);
        if NULL_LOG {
            hts::check_null_log_output(output)?;
        }
        let mut writer = io.writer(header.clone(), true, output)?;
        for item in reader.iterator()? {
            let mut rec = item?;
            rec.setHeader(header.clone())?;
            writer.addAlignment(rec)?;
        }
        writer.close()?;
        let _ = reader.close();
        Ok(())
    }
    fn blockCopyReheader<const NULL_LOG: bool>(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        header: &SAMFileHeader,
    ) -> NativeResult<()> {
        // The BAM shortcut writes a compressed header even for a .sam destination.
        let result = if NULL_LOG {
            BamFileIoUtils::reheaderBamFileWithHeaderCheck(header, input, output, io.md5, io.index, || {
                Err(std::io::Error::other(hts::null_log_error().to_string()))
            })
        } else {
            BamFileIoUtils::reheaderBamFileWithOptions(header, input, output, io.md5, io.index)
        };
        result.map_err(|e| {
            if let Some(sam) = e.get_ref().and_then(|cause| {
                cause.downcast_ref::<ruhtsjdk::htsjdk::samtools::SAMException>()
            }) {
                format!("{}: {sam}", sam.getClassName()).into()
            } else {
                e.into()
            }
        })
    }
    fn getHeaderFromFile(file: &str, io: &AlignmentIo) -> NativeResult<SAMFileHeader> {
        if SamReaderType::CRAM_TYPE.hasValidFileExtension(Some(file)) {
            // Only consume the CRAM file header and first container. No reference is needed.
            let mut stream = InputStreamUtils::fromReader(BufReader::new(File::open(file)?));
            let header = CramIO::readCramHeader(&mut stream)?;
            return Ok(Container::readSAMFileHeaderContainer(
                &header.getCRAMVersion(),
                &mut stream,
                Some(file),
            )?);
        }
        Ok(SamReaderFactory::makeDefault()
            .setValidationStringency(ValidationStringency::valueOf(&io.policy)?)
            .getFileHeader(file)?)
    }
}
