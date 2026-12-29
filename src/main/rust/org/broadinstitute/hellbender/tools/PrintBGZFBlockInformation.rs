//! PrintBGZFBlockInformation from the pinned GATK release.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::{BlockCompressedStreamConstants as BGZF, IOUtil},
};
use std::{
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    path::PathBuf,
};

struct BGZFBlockMetadata {
    blockOffset: i64,
    compressedSize: i32,
    uncompressedSize: i32,
}

impl BGZFBlockMetadata {
    fn new(blockOffset: i64, compressedSize: i32, uncompressedSize: i32) -> Self {
        Self { blockOffset, compressedSize, uncompressedSize }
    }
}

fn malformed(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Couldn't read file. Error was: Error while parsing BGZF file. with exception: {message}"))
}

fn readBytes(stream: &mut impl Read, mut buffer: &mut [u8]) -> HtsResult<i32> {
    let len = buffer.len();
    while !buffer.is_empty() {
        match stream.read(buffer) {
            Ok(0) if buffer.len() == len => return Ok(-1),
            Ok(0) => break,
            Ok(n) => buffer = &mut buffer[n..],
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(malformed(e)),
        }
    }
    // Each request fits inside MAX_COMPRESSED_BLOCK_SIZE.
    Ok((len - buffer.len()) as i32)
}

fn unpackInt16(buffer: &[u8], offset: usize) -> usize {
    usize::from(u16::from_le_bytes([buffer[offset], buffer[offset + 1]]))
}

fn unpackInt32(buffer: &[u8], offset: usize) -> i32 {
    i32::from_le_bytes([
        buffer[offset],
        buffer[offset + 1],
        buffer[offset + 2],
        buffer[offset + 3],
    ])
}

struct PrintBGZFBlockInformation<'a> {
    bgzfPath: PathBuf,
    bgzfPathString: &'a str,
    streamOffset: i64,
    outStream: BufWriter<Box<dyn Write>>,
}

impl<'a> PrintBGZFBlockInformation<'a> {
    fn onStartup(input: Option<&'a str>, output: Option<&str>) -> HtsResult<Self> {
        let input = input.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        let feature = HtsPath::new(input).map_err(|e| Failure(2, e.to_string()))?;
        let path = feature.toPath().map_err(|e| Failure(2, e.to_string()))?;
        if !path.exists() {
            return Err(Failure(2, format!("File {input} does not exist")));
        }
        let message=match IOUtil::isBlockCompressed(path) {
            Ok(true)=>None,
            Ok(false)=>Some("File is not a valid BGZF file. Could be a regular GZIP file, or some other non-BGZF format."),
            Err(_)=>Some("Unable to determine whether file is a valid BGZF file"),
        };
        if let Some(message) = message {
            let uri = feature.getURIString();
            let slash = if path.is_dir() && !uri.ends_with('/') {
                "/"
            } else {
                ""
            };
            return Err(Failure(
                2,
                format!("Couldn't read file {uri}{slash}. Error was: {message}"),
            ));
        }
        let out: Box<dyn Write> = if let Some(name) = output {
            Box::new(File::create(name).map_err(|e|{
                let error=e.to_string();
                let reason=error.split(" (os error ").next().unwrap_or(&error);
                Failure(2,format!("Couldn't write file {name} because Unable to open output file with exception {name} ({reason})"))
            })?)
        } else {
            Box::new(io::stdout())
        };
        Ok(Self {
            bgzfPath: path.to_owned(),
            bgzfPathString: input,
            streamOffset: 0,
            outStream: BufWriter::with_capacity(65536, out),
        })
    }

    fn processNextBlock(
        &mut self,
        stream: &mut impl Read,
        buffer: &mut [u8],
    ) -> HtsResult<Option<BGZFBlockMetadata>> {
        let streamSource = self.bgzfPathString;
        let blockAddress = self.streamOffset;
        let headerByteCount = readBytes(stream, &mut buffer[..BGZF::BLOCK_HEADER_LENGTH])?;
        if headerByteCount <= 0 {
            return Ok(None);
        }
        if headerByteCount != BGZF::BLOCK_HEADER_LENGTH as i32 {
            return Err(malformed(format!(
                "Incorrect header size for file: {streamSource}"
            )));
        }
        self.streamOffset = self.streamOffset.wrapping_add(headerByteCount as i64);
        let blockLength = unpackInt16(buffer, BGZF::BLOCK_LENGTH_OFFSET) + 1;
        if !(BGZF::BLOCK_HEADER_LENGTH..=buffer.len()).contains(&blockLength) {
            return Err(malformed(format!(
                "Unexpected compressed block length: {blockLength} for {streamSource}"
            )));
        }
        let remaining = blockLength - BGZF::BLOCK_HEADER_LENGTH;
        let dataByteCount = readBytes(stream, &mut buffer[BGZF::BLOCK_HEADER_LENGTH..blockLength])?;
        if dataByteCount != remaining as i32 {
            return Err(malformed(format!("Premature end of file: {streamSource}")));
        }
        self.streamOffset = self.streamOffset.wrapping_add(dataByteCount as i64);
        let uncompressedLength = unpackInt32(buffer, blockLength - 4);
        if uncompressedLength < 0 {
            return Err(malformed(format!(
                "{streamSource} has invalid uncompressed length: {uncompressedLength}"
            )));
        }
        Ok(Some(BGZFBlockMetadata::new(
            blockAddress, blockLength as i32, uncompressedLength,
        )))
    }

    fn doWork(&mut self) -> HtsResult<()> {
        let file = File::open(&self.bgzfPath).map_err(malformed)?;
        let mut stream = BufReader::with_capacity(128 * 1024, file);
        // Only bytes fully read in this iteration are inspected.
        let mut buffer = vec![0; BGZF::MAX_COMPRESSED_BLOCK_SIZE];
        let mut blockNumber = 0i32;
        let mut previousWasTerminator = false;
        let mut nonFinalTerminatorBlockIndices = Vec::new();
        // PrintStream retains output errors internally. This tool never calls checkError().
        let name = self
            .bgzfPath
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        let _ = writeln!(self.outStream, "BGZF block information for file: {name}\n");
        while let Some(info) = self.processNextBlock(&mut stream, &mut buffer)? {
            if previousWasTerminator {
                nonFinalTerminatorBlockIndices.push(blockNumber.to_string());
                let _=writeln!(self.outStream,"*******************************************************\nERROR: Premature BGZF 0-byte terminator block was found\nat block number: {blockNumber}\n*******************************************************\n");
            }
            blockNumber = blockNumber.wrapping_add(1);
            let _=writeln!(self.outStream,"Block #{blockNumber} at file offset {}\n\t- compressed size: {}\n\t- uncompressed size: {}\n",info.blockOffset,info.compressedSize,info.uncompressedSize);
            previousWasTerminator = info.uncompressedSize == 0;
        }
        if previousWasTerminator {
            let _=writeln!(self.outStream,"***************************************************************************\nFinal BGZF 0-byte terminator block FOUND as expected at block number {blockNumber}\n***************************************************************************\n");
        } else {
            let _=writeln!(self.outStream,"******************************************************\nERROR: Final BGZF 0-byte terminator block was MISSING!\n******************************************************\n");
        }
        if !nonFinalTerminatorBlockIndices.is_empty() {
            let _=writeln!(self.outStream,"***********************************************************\nERROR: Premature BGZF 0-byte terminator block(s) were found\nat block number(s): {}\n***********************************************************\n",nonFinalTerminatorBlockIndices.join(","));
        }
        Ok(())
    }

    fn onShutdown(&mut self) {
        let _ = self.outStream.flush();
    }
}

pub fn run_native_os(args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
    const FIELDS: &[Spec<'static>] = &[
        Spec::new("bgzf-file", "", false, false).required(),
        Spec::new("output", "O", false, false),
    ];
    crate::command_line_program_native::runFileCommand(
        args, FIELDS, crate::main_program::ToolUsage::PrintBGZFBlockInformation,
        "PrintBGZFBlockInformation", crate::tool_status::ToolStatus::Experimental,
        |args| {
            let mut tool = PrintBGZFBlockInformation::onStartup(
                args.get("bgzf-file").filter(|&v| v != "null"),
                args.get("output").filter(|&v| v != "null"),
            )?;
            let result = tool.doWork();
            tool.onShutdown();
            result?;
            let _ = writeln!(io::stdout(), "Tool returned:\n0");
            Ok(())
        },
    )
}
