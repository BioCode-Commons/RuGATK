//! Local two-column contamination files read before genotyper creation.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    standard_caller_argument_collection_native::SampleContamination,
    variant_walker_base_native::internal,
    x_read_lines_native::XReadLines,
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr},
    util::hash_map::HashMap,
};
use std::{collections::HashSet, path::Path};

fn malformed(detail: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {detail}"))
}

pub fn loadContaminationFile(
    file: &Path,
    defaultContaminationFraction: f64,
    sampleIDs: Option<&[&str]>,
    mut info: impl FnMut(&str),
) -> HtsResult<SampleContamination> {
    let mut entries: HashMap<String, f64> = HashMap::new();
    let mut nonSamples = Vec::new();
    let mut ignored = HashSet::new();
    let selected = sampleIDs.map(|ids| ids.iter().copied().collect::<HashSet<_>>());
    let reader = XReadLines::new(file, true, None, |e| {
        let absolute = std::path::absolute(file).unwrap_or_else(|_| file.to_owned());
        Failure(
            2,
            format!(
                "I/O Error while reading sample-contamination file {}: {e}",
                absolute.display()
            ),
        )
    })?;
    for line in reader {
        let line = line?;
        // The reader has applied String.trim and discarded empty lines.
        let mut fields = line.split('\t');
        let (Some(sample), Some(raw), None) = (fields.next(), fields.next(), fields.next()) else {
            return Err(malformed(format!("Contamination file must have exactly two, tab-delimited columns. Offending line:\n{line}")));
        };
        if sample.is_empty() || raw.is_empty() {
            return Err(malformed(format!("Contamination file can not have empty strings in either column. Offending line:\n{line}")));
        }
        let value=double::parseDouble(&JStr::from(raw)).map_err(|_|malformed(format!("Contamination file contains unparsable double in the second field. Offending line: {line}")))?;
        if entries.containsKey(sample).map_err(internal)? {
            return Err(malformed(format!(
                "Contamination file contains duplicate entries for input name {sample}"
            )));
        }
        // Keep Java's two comparisons. A parsed NaN is accepted.
        if value < 0.0 || value > 1.0 {
            return Err(malformed(format!("Contamination file contains unacceptable contamination value (must be 0<=x<=1): {line}")));
        }
        if selected.as_ref().is_none_or(|set| set.contains(sample)) {
            entries.put(sample.to_owned(), value).map_err(internal)?;
        } else if ignored.insert(sample.to_owned()) {
            nonSamples.push(sample.to_owned());
        }
    }
    if !entries.isEmpty().map_err(internal)? {
        let included = entries
            .keySet()
            .map_err(internal)?
            .map(String::as_str)
            .collect::<Vec<_>>();
        info(&format!("The following samples were found in the Contamination file and will be processed at the contamination level therein: [{}]",included.join(", ")));
        if let Some(ids) = sampleIDs {
            let mut missing = Vec::new();
            for &sample in ids {
                if !entries.containsKey(sample).map_err(internal)? {
                    missing.push(sample);
                }
            }
            if !missing.is_empty() {
                info(&format!("The following samples were NOT found in the Contamination file and will be processed at the default contamination level: [{}]",missing.join(", ")));
            }
        }
    }
    if !nonSamples.is_empty() {
        info(&format!("The following entries were found in the Contamination file but were not SAMPLEIDs. They will be ignored: [{}]",nonSamples.join(", ")));
    }
    let mut result = SampleContamination::new(defaultContaminationFraction);
    result.setSampleContamination(entries)?;
    Ok(result)
}
