//! GATK 4.7 IGV track output. The assembly-region walker supplies one score per row.
#![allow(non_snake_case)]

use crate::{annotation_utils_native::formatDecimals, simple_interval::SimpleInterval};
use std::io::{self, Write};

pub fn printIGVFormatHeader(
    out: &mut impl Write,
    graphType: &str,
    columns: &[&str],
) -> io::Result<()> {
    writeln!(out, "#track graphType={graphType}")?;
    writeln!(
        out,
        "Chromosome\tStart\tEnd\tFeature\t{}",
        columns.join("\t")
    )
}

pub fn printIGVFormatRow(
    out: &mut impl Write,
    loc: &SimpleInterval,
    featureName: &str,
    values: &[f64],
) -> io::Result<()> {
    // Transform [start,end] into zero-based, half-open coordinates.
    write!(
        out,
        "{}\t{}\t{}\t{featureName}",
        loc.getContig(),
        loc.getGA4GHStart(),
        loc.getGA4GHEnd(),
    )?;
    for value in values {
        write!(out, "\t{}", formatDecimals::<5>(*value))?;
    }
    writeln!(out)
}
