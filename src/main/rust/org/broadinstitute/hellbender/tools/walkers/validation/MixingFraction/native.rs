//! GATK 4.7.0.0 MixingFraction table output for the native variant walker.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker::native::user};
use rupicard_jdk::java::lang::double;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

pub(crate) struct MixingFraction<'a> {
    sample: &'a str,
    mixingFraction: f64,
}

impl<'a> MixingFraction<'a> {
    pub fn new(sample: &'a str, mixingFraction: f64) -> Self {
        Self {
            sample,
            mixingFraction,
        }
    }
    pub fn getSample(&self) -> &str {
        self.sample
    }
    pub fn getMixingFraction(&self) -> f64 {
        self.mixingFraction
    }

    pub fn writeMixingFractions(rows: &[Self], output: &str) -> HtsResult<()> {
        let error = |_| {
            user(format!(
                "Encountered an IO exception while trying to create output file {output}."
            ))
        };
        let mut writer = BufWriter::new(File::create(output).map_err(error)?);
        writeln!(writer, "SAMPLE\tMIXING_FRACTION").map_err(error)?;
        for row in rows {
            let name = row.getSample();
            if name.contains(['\t', '\r', '\n', '"', '\\']) {
                let escaped = name.replace('\\', "\\\\").replace('"', "\\\"");
                write!(writer, "\"{escaped}\"").map_err(error)?;
            } else {
                writer.write_all(name.as_bytes()).map_err(error)?;
            }
            writeln!(writer, "\t{}", double::toString(row.getMixingFraction())).map_err(error)?;
        }
        writer.flush().map_err(error)
    }
}
