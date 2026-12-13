//! Resolve GATK's inline SAM-style locations against the selected dictionary.
#![allow(non_snake_case)]
use crate::genome_loc::GenomeLoc;
use crate::reference_types::{Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
pub(crate) fn parseGenomeLoc(
    env: &mut JNIEnv,
    raw: &str,
    dictionary: &JObject,
) -> HtsResult<GenomeLoc> {
    let raw = raw.trim_matches(|ch| ch <= ' ');
    if raw.eq_ignore_ascii_case("unmapped") {
        return Ok(GenomeLoc::UNMAPPED);
    }
    let found = crate::interval_utils::getResolvedIntervals(env, raw, dictionary)?;
    match found.as_slice() {
        [one] if one.stop <= one.length => Ok(*one),
        [one] => Err(Failure(2, format!(
            "Badly formed genome unclippedLoc: Parameters to GenomeLocParser are incorrect:The genome loc coordinates {}-{} exceed the contig size ({})",
            one.start, one.stop, one.length
        ))),
        [] => Err(Failure(2, format!(
            "Badly formed genome unclippedLoc: Query interval \"{raw}\" is not valid for this input."
        ))),
        _ => {
            let mut names = Vec::with_capacity(found.len());
            for loc in found {
                let rec = env.call_method(dictionary, "getSequence", "(I)Lhtsjdk/samtools/SAMSequenceRecord;", &[loc.index.into()])?.l()?;
                names.push(crate::reference_types::text(env, &rec, "getSequenceName")?);
            }
            Err(Failure(2, format!(
                concat!("Badly formed genome unclippedLoc: The query interval \"{}\" is ambiguous and can be interpreted as a query against more than one contig: \"{}\". ",
                        "The ambiguity can be resolved by providing the interval in a BED file (using zero-based, half-open coordinates)."),
                raw, names.join(" or ")
            )))
        }
    }
}
pub(crate) fn createPaddedGenomeLoc(region: GenomeLoc, padding: i32) -> HtsResult<GenomeLoc> {
    if region == GenomeLoc::UNMAPPED || padding == 0 {
        return Ok(region);
    }
    let start = region.start.wrapping_sub(padding).max(1);
    let stop = region.stop.wrapping_add(padding).min(region.length);
    if stop < 1 || start > region.length {
        return Err(Failure(3, "Padded interval is outside its contig".into()));
    }
    Ok(GenomeLoc {
        start,
        stop,
        ..region
    })
}
