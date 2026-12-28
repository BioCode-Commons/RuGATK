//! Indexed FASTA dictionary and ordered raw slices for the reference worker.
use gatk_rs::reference_context_native::checkFastaPath;
use ruhtsjdk::htsjdk::samtools::{
    reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory as Fasta},
    util::FormatUtil,
};
use std::{
    env,
    io::{self, Write},
    path::Path,
    process::ExitCode,
};

// Only the compatibility build still uses the legacy interval command.
#[cfg(feature = "htsjdk-jni")]
mod reference_jvm;

fn dictionary(reference: &dyn ReferenceSequenceFile, out: &mut dyn Write) -> Result<(), String> {
    let dict = reference
        .getSequenceDictionary()
        .filter(|dict| !dict.isEmpty())
        .ok_or("java.lang.IllegalArgumentException: FASTA input must have a dictionary")?;
    for record in dict.getSequences() {
        let name = record
            .getSequenceName()
            .ok_or("java.lang.NullPointerException")?;
        writeln!(out, "{name}\t{}", record.getSequenceLength()).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn slices(
    reference: &mut dyn ReferenceSequenceFile,
    triples: &[String],
    out: &mut dyn Write,
) -> Result<(), String> {
    let format = FormatUtil::new();
    let coordinate = |s: &str| {
        format
            .parseLong(s)
            .map_err(|e| format!("java.lang.NumberFormatException: {e}"))
    };
    // Parse each request in order. A later failure must leave earlier output intact.
    for iv in triples.chunks_exact(3) {
        let start = coordinate(&iv[1])?;
        let end = coordinate(&iv[2])?;
        let seq = reference
            .getSubsequenceAt(&iv[0], start, end)
            .map_err(|e| e.toString())?
            .ok_or("java.lang.NullPointerException")?;
        let bases = seq.getBases();
        if bases.len() as i64 != end.wrapping_sub(start).wrapping_add(1) {
            return Err("java.lang.IllegalStateException: truncated HTSJDK reference slice".into());
        }
        out.write_all(bases).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn read() -> Result<ExitCode, String> {
    // Native tools must see the complete command, including global version
    // requests, before argument-file expansion and required-argument checks.
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
    if matches!(env::args().nth(1).as_deref(), Some("CountBasesInReference" | "CompareIntervalLists")) {
        return Ok(gatk_rs::main_program::mainEntry());
    }
    let args: Vec<_> = env::args().skip(1).collect();
    #[cfg(feature = "htsjdk-jni")]
    if let Some((tool, options)) = args.split_first() {
        match tool.as_str() {
            "CountBasesInReference" => {
                let options = env::args_os().skip(2).collect::<Vec<_>>();
                return Ok(gatk_rs::count_bases_in_reference::run_os(&options));
            }
            "CompareIntervalLists" => {
                return reference_jvm::with_tool_dependencies(
                    reference_jvm::pinned_jvm::READ_COMMAND,
                    false,
                    |env| Ok(gatk_rs::compare_interval_lists::run_worker(env, options)),
                )
            }
            _ => {}
        }
    }
    let [path, operation, rest @ ..] = args.as_slice() else {
        return Err("java.lang.IllegalArgumentException: expected FASTA path and operation".into());
    };
    let path = Path::new(path);
    if operation == "checked-dictionary" && rest.is_empty() {
        if let Err(failure) = checkFastaPath(path) {
            if failure.0 != 2 {
                return Err(failure.1);
            }
            writeln!(io::stdout().lock(), "{}", failure.1).map_err(|e| e.to_string())?;
            return Ok(ExitCode::from(2));
        }
    }
    let mut reference = Fasta::getReferenceSequenceFile(path).map_err(|e| e.toString())?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    let result = if !reference.isIndexed() {
        Err("java.lang.IllegalArgumentException: FASTA input must have an index".into())
    } else {
        match operation.as_str() {
            "dictionary" | "checked-dictionary" if rest.is_empty() => {
                dictionary(reference.as_ref(), &mut out)
            }
            "slices" if rest.len() % 3 == 0 => slices(reference.as_mut(), rest, &mut out),
            _ => {
                Err("java.lang.IllegalArgumentException: invalid reference input operation".into())
            }
        }
    };
    let flushed = out.flush().map_err(|e| e.to_string());
    let closed = reference
        .close()
        .map_err(|e| format!("java.io.IOException: {e}"));
    result.and(flushed).and(closed).map(|_| ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    match read() {
        Ok(code) => code,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
