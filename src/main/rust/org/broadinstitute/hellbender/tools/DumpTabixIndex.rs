//! Local DumpTabixIndex with the byte order and reporting conventions of GATK 4.7.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::{
    io::IOPath,
    samtools::util::{FileExtensions, IOUtil},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    process::ExitCode,
};

const RUNTIME: &str = "java.lang.RuntimeException";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("tabix-index", "I", false, false).required().taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
];

fn read_error(_: io::Error) -> Failure {
    Failure(2, "Trouble reading index.".into())
}

fn readByte(stream: &mut impl Read) -> HtsResult<u8> {
    let mut bytes = [0];
    stream.read_exact(&mut bytes).map_err(read_error)?;
    Ok(bytes[0])
}

fn readShort(stream: &mut impl Read) -> HtsResult<i32> {
    let mut bytes = [0; 2];
    stream.read_exact(&mut bytes).map_err(read_error)?;
    Ok(i32::from(u16::from_le_bytes(bytes)))
}

fn readInt(stream: &mut impl Read) -> HtsResult<i32> {
    Ok(readShort(stream)? | (readShort(stream)? << 16))
}

fn readLong(stream: &mut impl Read) -> HtsResult<u64> {
    let mut bytes = [0; 8];
    stream.read_exact(&mut bytes).map_err(read_error)?;
    Ok(u64::from_le_bytes(bytes))
}

fn readContigNames(stream: &mut impl Read, nNames: i32, namesLen: i32) -> HtsResult<Vec<String>> {
    if nNames < 0 {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("Illegal Capacity: {nNames}"),
        ));
    }
    // Do not reserve based on untrusted index sizes.
    let mut names = Vec::new();
    let mut nBytesRead = 0_i32;
    for _ in 0..nNames {
        let mut name = String::new();
        loop {
            let byte = readByte(stream)?;
            nBytesRead = nBytesRead.wrapping_add(1);
            if byte == 0 {
                break;
            }
            // GATK appends each unsigned byte as one character.
            name.push(char::from(byte));
        }
        names.push(name);
    }
    if nBytesRead != namesLen {
        return Err(Failure(
            2,
            "Contig names didn't have the correct length.".into(),
        ));
    }
    Ok(names)
}

fn dumpTabixIndex(stream: &mut impl BufRead, out: &mut impl Write) -> HtsResult<()> {
    // PrintStream defers write failures until checkError, after the entire input.
    let mut trouble = false;
    macro_rules! print_to {
        ($($arg:tt)*) => { trouble |= write!(out, $($arg)*).is_err() };
    }
    for &expected in b"TBI\x01" {
        if readByte(stream)? != expected {
            return Err(Failure(2, "Incorrect magic number for tabix index".into()));
        }
    }
    let nTigs = readInt(stream)?;
    let format = readInt(stream)?;
    let seqCol = readInt(stream)?;
    let begCol = readInt(stream)?;
    let endCol = readInt(stream)?;
    let meta = char::from_u32(readInt(stream)? as u16 as u32).unwrap_or('?');
    let skip = readInt(stream)?;
    let namesLen = readInt(stream)?;
    print_to!("#tigs\tformat\tseqCol\tbegCol\tendCol\tmetaChr\tskip\n");
    print_to!("{nTigs}\t{format}\t{seqCol}\t{begCol}\t{endCol}\t{meta}\t{skip}\n\n");
    for tigName in readContigNames(stream, nTigs, namesLen)? {
        print_to!("{tigName} binned index:\n");
        for _ in 0..readInt(stream)? {
            let binNo = readInt(stream)?;
            let nChunks = readInt(stream)?;
            if binNo > 37448 {
                if nChunks != 2 {
                    return Err(Failure(2, format!("pseudobin has {nChunks} chunks")));
                }
                let chunkStart = readLong(stream)?;
                let chunkEnd = readLong(stream)?;
                let nMapped = readLong(stream)? as i64;
                let nUnmapped = readLong(stream)? as i64;
                // The original uses chunkStart's low word even for the pseudobin end.
                print_to!("{tigName} summary: mapped={nMapped}\tplaced={nUnmapped}\tstart={:x}:{:x}\tend={:x}:{:x}\n",
                    chunkStart >> 16, chunkStart & 0xffff, chunkEnd >> 16, chunkStart & 0xffff);
                continue;
            }
            let (first, width, unit) = match binNo {
                0 => (0, 512, 'M'),
                ..=8 => (1, 64, 'M'),
                ..=72 => (9, 8, 'M'),
                ..=584 => (73, 1, 'M'),
                ..=4680 => (585, 128, 'K'),
                _ => (4681, 16, 'K'),
            };
            let start = binNo.wrapping_sub(first).wrapping_mul(width);
            print_to!(
                "{binNo}\t{tigName}:{start}{unit}-{}{unit}\t",
                start.wrapping_add(width)
            );
            for _ in 0..nChunks {
                let a = readLong(stream)?;
                let b = readLong(stream)?;
                print_to!(
                    "\t{:x}:{:x}->{:x}:{:x}",
                    a >> 16,
                    a & 0xffff,
                    b >> 16,
                    b & 0xffff
                );
            }
            print_to!("\n");
        }
        let nIntervals = readInt(stream)?;
        print_to!("\n{tigName} linear index:\n");
        for i in 0..nIntervals {
            let off = readLong(stream)?;
            print_to!(
                "{}K\t{:x}:{:x}\n",
                i.wrapping_mul(16),
                off >> 16,
                off & 0xffff
            );
        }
    }
    if !stream.fill_buf().map_err(read_error)?.is_empty() {
        let nUnmapped = readLong(stream)? as i64;
        print_to!("{nUnmapped} unplaced reads.\n");
    }
    if !stream.fill_buf().map_err(read_error)?.is_empty() {
        return Err(Failure(2, "Unexpected data follows index.".into()));
    }
    if out.flush().is_err() || trouble {
        return Err(Failure(2, "Trouble writing output.".into()));
    }
    Ok(())
}

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let input = GATKPath::fromArguments(args, "tabix-index")?;
    let output = GATKPath::fromArguments(args, "output")?;
    // An explicitly cleared required scalar is accepted by Barclay. Fail
    // at its first use, preserving the extension check before output creation.
    let input = input.as_ref().ok_or_else(|| exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.hasExtension(String)" because "this.tabixIndexFile" is null"#,
    ))?.asHtsPath();
    if !input
        .hasExtension(FileExtensions::TABIX_INDEX)
        .map_err(|e| exception(RUNTIME, e))?
    {
        return Err(Failure(2, "Expected a .tbi file as input.".into()));
    }
    let output = output.ok_or_else(|| exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getOutputStream()" because "this.outputFile" is null"#,
    ))?;
    let out = output.getOutputStream()?;
    // GATKPath.getInputStream reports provider path failures as user errors.
    // Keep the local gzip reader and the original output-before-input order.
    let path = input.toPath().map_err(|e| Failure(2, e.to_string()))?;
    let raw = input.getRawInputString();
    let file = IOUtil::openGzipFileForReading(path).map_err(|e| {
        if e.getCause()
            .is_some_and(|cause| cause.raw_os_error().is_some())
        {
            exception(
                RUNTIME,
                format!(
                    "Could not create open input stream for {raw} (as URI {})",
                    input.getURIString()
                ),
            )
        } else {
            Failure(2, "Trouble reading index.".into())
        }
    })?;
    dumpTabixIndex(&mut BufReader::new(file), &mut BufWriter::new(out))
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        OPTIONS,
        crate::main_program::ToolUsage::DumpTabixIndex,
        None,
        |_| Ok(()),
        |args, ()| doWork(args),
    )
}
