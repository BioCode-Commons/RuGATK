//! Length-framed FASTA output for the reference command driver.
//! RuHTSJDK owns wrapping, record offsets, checksums and dictionary serialization.
use ruhtsjdk::htsjdk::samtools::reference::{
    FastaReferenceWriter, FastaReferenceWriterBuilder, FastaReferenceWriterError,
};
use std::{
    env,
    fs::File,
    io::{self, BufWriter, Read},
    process::ExitCode,
};

fn diagnostic(error: FastaReferenceWriterError) -> String {
    match error.getMessage() {
        Some(message) => format!("{}: {message}", error.className()),
        None => error.className().to_owned(),
    }
}

// Open in the builder's order. Keep the failed path for the NIO diagnostic
// without preflighting or re-opening the destination.
fn output(path: &str) -> Result<BufWriter<File>, String> {
    File::create(path).map(BufWriter::new).map_err(|error| {
        let kind = match error.kind() {
            io::ErrorKind::NotFound => "NoSuchFileException",
            io::ErrorKind::PermissionDenied => "AccessDeniedException",
            _ => {
                let text = error.to_string();
                let reason = text.split(" (os error ").next().unwrap_or(&text);
                return format!("java.nio.file.FileSystemException: {path}: {reason}");
            }
        };
        format!("java.nio.file.{kind}: {path}")
    })
}

fn open(paths: &[String], width: i32) -> Result<FastaReferenceWriter<'static>, String> {
    FastaReferenceWriterBuilder::checkBasesPerLine(width).map_err(diagnostic)?;
    let mut builder = FastaReferenceWriterBuilder::new();
    builder.setBasesPerLine(width);
    if [".gz", ".gzip", ".bfq"].iter().any(|ext| paths[0].ends_with(ext)) {
        // The file overload installs the BGZF stream and its GZI sidecar.
        builder
            .setFastaFile(&paths[0])
            .setIndexFile(&paths[1])
            .setDictFile(&paths[2]);
    } else {
        builder
            .setFastaOutput(output(&paths[0])?)
            .setIndexOutput(output(&paths[1])?)
            .setDictOutput(output(&paths[2])?);
    }
    builder.build().map_err(diagnostic)
}

fn field(input: &mut impl Read) -> io::Result<Vec<u8>> {
    let mut size = [0; 4];
    input.read_exact(&mut size)?;
    let length = i32::from_be_bytes(size);
    if length <= 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected nonempty FASTA writer field",
        ));
    }
    let mut result = Vec::new();
    result
        .try_reserve_exact(length as usize)
        .map_err(io::Error::other)?;
    result.resize(length as usize, 0);
    input.read_exact(&mut result)?;
    Ok(result)
}

fn write_records(writer: &mut FastaReferenceWriter<'_>, width: i32, count: i32) -> Result<(), String> {
    let mut input = io::BufReader::new(io::stdin().lock());
    for index in 1..=count {
        let description = String::from_utf8(field(&mut input).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let bases = field(&mut input).map_err(|e| e.to_string())?;
        writer
            .appendSequenceWithWidth(&index.to_string(), description.as_str(), width, &bases)
            .map_err(diagnostic)?;
    }
    let mut tail = [0];
    if input.read(&mut tail).map_err(|e| e.to_string())? != 0 {
        return Err("extra FASTA writer input".into());
    }
    Ok(())
}

fn write() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [_, _, _, width, count] = args.as_slice() else {
        return Err("expected FASTA, FAI, dictionary, width and count".into());
    };
    let width = width.parse::<i32>().map_err(|e| e.to_string())?;
    let count = count.parse::<i32>().map_err(|e| e.to_string())?;
    if count < 0 {
        return Err("negative FASTA sequence count".into());
    }
    gatk_rs::with_reference_output_compression(&args[0], || write_to(&args[..3], width, count))
}

fn write_to(paths: &[String], width: i32, count: i32) -> Result<(), String> {
    let mut writer = open(paths, width)?;
    let result = write_records(&mut writer, width, count);
    // Always close, including on a broken input frame. Preserve the first error.
    let closed = match writer.close() {
        Err(FastaReferenceWriterError::IllegalState(_)) if count == 0 => Ok(()),
        other => other.map_err(diagnostic),
    };
    result.and(closed)
}

fn main() -> ExitCode {
    match write() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
