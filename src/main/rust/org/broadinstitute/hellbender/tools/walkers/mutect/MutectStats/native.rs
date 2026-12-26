//! MutectStats.java. Reader and writer for Mutect2 statistic/value tables.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    pileup_summary_native::writeField,
    table_reader_native::{DataLine, TableReader},
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::double;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub(crate) struct MutectStats {
    pub(crate) statistic: String,
    pub(crate) value: f64,
}

impl MutectStats {
    fn createRecord(line: DataLine<'_>) -> HtsResult<Self> {
        Ok(Self {
            statistic: line.get("statistic")?.to_owned(),
            value: line.getDouble("value")?,
        })
    }

    pub(crate) fn readFromFile(path: &Path) -> HtsResult<Vec<Self>> {
        TableReader::new(path)?.toList(Self::createRecord)
    }

    pub(crate) fn writeToFile<'a>(
        records: impl Iterator<Item = &'a Self>,
        output: &Path,
    ) -> HtsResult<()> {
        let io = |_| {
            user(format!(
                "Encountered an IO exception while writing to {}.",
                output.display()
            ))
        };
        let mut writer = BufWriter::new(File::create(output).map_err(io)?);
        writeln!(writer, "statistic\tvalue").map_err(io)?;
        for stat in records {
            writeField(&mut writer, &stat.statistic).map_err(io)?;
            writeln!(writer, "\t{}", double::toString(stat.value)).map_err(io)?;
        }
        writer.flush().map_err(io)
    }
}
