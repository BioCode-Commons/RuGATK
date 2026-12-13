//! Reference-only traversal over successive blocks in GATK interval order.
//! The original reference source handles interval files, case and IUPAC codes.
use crate::htsjdk_io;
use std::ffi::OsStr;

pub(crate) fn visit_bases(
    reference: &str,
    intervals: &[String],
    mut visit: impl FnMut(&[u8]) -> Result<(), String>,
) -> Result<(), String> {
    let mut args = vec![OsStr::new(reference), OsStr::new("traverse-bases")];
    args.extend(intervals.iter().map(OsStr::new));
    htsjdk_io::with_stream(
        "org.biocodecommons.rugatk.io.ReferenceInput",
        &args,
        |reader| loop {
            let bases = reader.fill_buf().map_err(|e| e.to_string())?;
            if bases.is_empty() {
                return Ok(());
            }
            visit(bases)?;
            let count = bases.len();
            reader.consume(count);
        },
    )
}
