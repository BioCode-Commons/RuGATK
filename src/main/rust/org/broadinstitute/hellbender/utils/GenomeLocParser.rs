//! Resolve GATK's inline SAM-style locations against the selected dictionary.
#![allow(non_snake_case)]
use crate::genome_loc::GenomeLoc;
use crate::java_stack_trace::{CallerScope, Site};
use crate::reference_types::{Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
const MALFORMED_GENOME_LOC: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$MalformedGenomeLoc";

fn malformed_genome_loc(message: String, source: &[(&'static str, i32)]) -> Failure {
    let error = Failure(2, message);
    let callers = CallerScope::frames();
    // Only attach traces when a caller tracks the full initialization path.
    if !callers.iter().any(|site| {
        site.method == "initializeIntervals" && matches!(
            site.class,
            "org.broadinstitute.hellbender.engine.GATKTool"
                | "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport"
        )
    }) {
        return error;
    }
    let class = "org.broadinstitute.hellbender.utils.GenomeLocParser";
    let sites: Vec<_> = source.iter()
        .map(|&(method, line)| Site::new(class, method, "GenomeLocParser.java", line))
        .chain(callers)
        .collect();
    error.with_java_trace(MALFORMED_GENOME_LOC, &sites)
}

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
        // SAMSequenceRecord.UNKNOWN_SEQUENCE_LENGTH is zero. GATK skips the end check in this case.
        [one] if one.length == 0 || one.stop <= one.length => Ok(*one),
        [one] => Err(malformed_genome_loc(
            format!("Badly formed genome unclippedLoc: Parameters to GenomeLocParser are incorrect:The genome loc coordinates {}-{} exceed the contig size ({})",
                one.start, one.stop, one.length),
            &[("vglHelper", 280), ("validateGenomeLoc", 247), ("createGenomeLoc", 185), ("parseGenomeLoc", 325)],
        )),
        [] => Err(malformed_genome_loc(
            format!("Badly formed genome unclippedLoc: Query interval \"{raw}\" is not valid for this input."),
            &[("getUnambiguousInterval", 351), ("parseGenomeLoc", 310)],
        )),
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
pub(crate) fn createPaddedGenomeLoc(region: GenomeLoc, padding: i32) -> Option<GenomeLoc> {
    if region == GenomeLoc::UNMAPPED || padding == 0 {
        return Some(region);
    }
    let start = region.start.wrapping_sub(padding).max(1);
    let stop = region.stop.wrapping_add(padding).min(region.length);
    if stop < 1 || start > region.length {
        return None;
    }
    Some(GenomeLoc {
        start,
        stop,
        ..region
    })
}

/// GenomeLocParser logs the dictionary when constructing the parser at DEBUG.
pub(crate) fn logDictionary(env: &mut JNIEnv, dict: &JObject) -> HtsResult<()> {
    const OWNER: &str = "org.broadinstitute.hellbender.utils.GenomeLocParser";
    crate::logging_utils::log(env, OWNER, "debug", "Prepared reference sequence contig dictionary")?;
    let count = env.call_method(dict, "size", "()I", &[])?.i()?;
    for index in 0..count {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let record = env.call_method(dict, "getSequence",
                "(I)Lhtsjdk/samtools/SAMSequenceRecord;", &[index.into()])?.l()?;
            let name = crate::reference_types::text(env, &record, "getSequenceName")?;
            let length = env.call_method(&record, "getSequenceLength", "()I", &[])?.i()?;
            crate::logging_utils::log(env, OWNER, "debug", &format!(" {name} ({length} bp)"))
        })?;
    }
    Ok(())
}
