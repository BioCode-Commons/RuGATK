//! ContaminationRecord.java, one-row contamination report.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    pileup_summary_native::writeField,
    queryname_sam::exception,
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::double;
use std::{fs::File, io::{BufWriter, Write}, path::Path};

pub(crate) fn writeToFile(
    sample: Option<&str>, (contamination, error): (f64, f64), output: &Path,
) -> HtsResult<()> {
    let io = |_| user(format!("Encountered an IO exception while writing to {}.", output.display()));
    let mut out = BufWriter::new(File::create(output).map_err(io)?);
    writeln!(out, "sample\tcontamination\terror").map_err(io)?;
    // DataLine.set rejects a leading comment prefix. unpack rejects a missing value.
    let sample = sample.ok_or_else(|| exception(
        "java.lang.IllegalStateException", "some data line value remains undefined: e.g. column 'sample' index 0",
    ))?;
    if sample.starts_with('#') {
        return Err(exception("java.lang.IllegalArgumentException",
            "the value of the first column cannot start with the comment prefix: #"));
    }
    writeField(&mut out, sample).map_err(io)?;
    writeln!(out, "\t{}\t{}", double::toString(contamination), double::toString(error)).map_err(io)?;
    out.flush().map_err(io)
}

pub(crate) fn readFromFile(path:&Path)->HtsResult<Vec<(String,f64,f64)>>{
    crate::table_reader_native::TableReader::new(path)?.toList(|line|Ok((
        line.get("sample")?.to_owned(),line.getDouble("contamination")?,line.getDouble("error")?
    )))
}
