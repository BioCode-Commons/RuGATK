//! Shared local VCF input and argument handling for native variant walkers.
#[path = "VariantWalker/native.rs"]
pub(crate) mod native;
use crate::simple_interval::SimpleInterval;
use std::collections::BTreeMap;
pub(crate) const DRIVING_VARIANT_FILE: &str = "drivingVariantFile";

// CLI traversal resolves contig names and open ends against the input dictionary.
pub(crate) fn parse_traversal_interval(
    spec: &str,
    lengths: &BTreeMap<String, i32>,
) -> Result<SimpleInterval, String> {
    if let Some(length) = lengths.get(spec) {
        if *length == 0 {
            return Err(format!("unknown length for interval {spec}"));
        }
        return Ok(SimpleInterval::new(Some(spec), 1, *length)?);
    }
    let (contig, bounds) = spec
        .rsplit_once(':')
        .ok_or_else(|| format!("unknown contig or unsupported interval file {spec}"))?;
    let length = lengths
        .get(contig)
        .ok_or_else(|| format!("unknown contig {contig}"))?;
    let coordinate = |v: &str| {
        v.replace(',', "")
            .parse::<i32>()
            .map_err(|_| format!("invalid interval {spec}"))
    };
    let (start, end) = if let Some((start, end)) = bounds.split_once('-') {
        (coordinate(start)?, coordinate(end)?)
    } else if let Some(start) = bounds.strip_suffix('+') {
        (coordinate(start)?, *length)
    } else {
        let pos = coordinate(bounds)?;
        (pos, pos)
    };
    // GenomeLocParser.validateGenomeLoc omits the upper bound check for
    // unknown lengths in a dictionary inferred from a feature index.
    if start < 1 || start > end || (*length != 0 && end > *length) {
        return Err(format!("interval outside contig or reversed: {spec}"));
    }
    Ok(SimpleInterval::new(Some(contig), start, end)?)
}
