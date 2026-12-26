//! MinorAlleleFractionRecord.java, tumor segment table.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    pileup_summary_native::writeField,
    queryname_sam::exception,
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::double;
use std::{fs::File, io::{BufWriter, Write}, path::Path};

pub(crate) fn writeToFile<'a>(
    sample: Option<&str>, records: impl Iterator<Item=(&'a str, i32, i32, f64)>, output: &Path,
) -> HtsResult<()> {
    let io = |_| user(format!("Encountered an IO exception while writing to {}.", output.display()));
    let mut out = BufWriter::new(File::create(output).map_err(io)?);
    writeField(&mut out, &format!("#<METADATA>SAMPLE={}", sample.unwrap_or("null"))).map_err(io)?;
    writeln!(out, "\ncontig\tstart\tend\tminor_allele_fraction").map_err(io)?;
    for (contig, start, end, maf) in records {
        if contig.starts_with('#') {
            return Err(exception("java.lang.IllegalArgumentException",
                "the value of the first column cannot start with the comment prefix: #"));
        }
        writeField(&mut out, contig).map_err(io)?;
        writeln!(out, "\t{start}\t{end}\t{}", double::toString(maf)).map_err(io)?;
    }
    out.flush().map_err(io)
}

pub(crate) struct MinorAlleleFractionRecord {
    pub interval:ruhtsjdk::htsjdk::samtools::util::Interval,
    pub minorAlleleFraction:f64,
}
pub(crate) fn readFromFile(path:&Path)->HtsResult<(Option<String>,Vec<MinorAlleleFractionRecord>)>{
    let mut reader=crate::table_reader_native::TableReader::new(path)?;
    let records=reader.toList(|line|{
        let contig=line.get("contig")?;
        let start=line.getInt("start")?;
        let end=line.getInt("end")?;
        let minorAlleleFraction=line.getDouble("minor_allele_fraction")?;
        crate::simple_interval::SimpleInterval::new(Some(contig),start,end)
            .map_err(|e|exception("java.lang.IllegalArgumentException",e))?;
        Ok(MinorAlleleFractionRecord{
            interval:ruhtsjdk::htsjdk::samtools::util::Interval::new(contig,start,end),
            minorAlleleFraction
        })
    })?;
    Ok((reader.getMetadata("SAMPLE").map(str::to_owned),records))
}
