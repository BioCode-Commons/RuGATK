//! VQSLODTranche.java version 6 scattered tranche reader.
use super::{mergeAndConvertTranchesWith, BTreeMap, Lod, Tranche, TruthSensitivityTranche};
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    tranche::{native::*, Bindings},
    variant_recalibrator_argument_collection::Mode,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{io::{BufRead, BufReader}, path::Path};

fn parseTranche(bindings: &Bindings) -> HtsResult<Tranche> {
    let row = Tranche {
        minVQSLod: getRequiredDouble(bindings, "minVQSLod")?,
        numKnown: getOptionalLong(bindings, "numKnown", -1)?,
        knownTiTv: getOptionalDouble(bindings, "knownTiTv", -1.0)?,
        numNovel: getRequiredLong(bindings, "numNovel")?,
        novelTiTv: getRequiredDouble(bindings, "novelTiTv")?,
        accessibleTruthSites: getOptionalInteger(bindings, "accessibleTruthSites", -1)?,
        callsAtTruthSites: getOptionalInteger(bindings, "callsAtTruthSites", -1)?,
    };
    let model = bindings.get("model")
        .ok_or_else(|| exception("java.lang.NullPointerException", "Name is null"))?;
    if Mode::valueOf(model).is_none() {
        return Err(exception("java.lang.IllegalArgumentException", format!(
            "No enum constant org.broadinstitute.hellbender.tools.walkers.vqsr.VariantRecalibratorArgumentCollection.Mode.{model}"
        )));
    }
    row.validate(bindings.get("filterName").copied())?;
    Ok(row)
}

pub(crate) fn readTranches(path: &Path, raw: &str) -> HtsResult<Vec<Tranche>> {
    let mut header: Option<Vec<String>> = None;
    let mut rows: Vec<Tranche> = Vec::new();
    let mut previous: Option<[String; 7]> = None;
    let stream = IOUtil::openFileForReading(path)
        .map_err(|e| Failure(2, format!("Couldn't read file {raw}. Error reading tranch input. Error: {e}")))?;
    // XReadLines uses BufferedReader.readLine, String.trim and skips blanks.
    let mut reader = BufReader::new(stream);
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if reader.read_until(b'\n', &mut buf)
            .map_err(|e| exception("java.io.UncheckedIOException", e))? == 0 {
            break;
        }
        let raw_line = String::from_utf8_lossy(&buf);
        for line in raw_line.split('\r') {
            let line = line.trim_matches(|c| c <= ' ');
            if line.is_empty() { continue; }
            if line.starts_with('#') {
                if line.contains("Version") {
                    let mut fields = line.split(|c: char| c.is_ascii_whitespace() || c == '\x0b')
                        .filter(|s| !s.is_empty());
                    let mut n = 0;
                    let version = fields.by_ref().inspect(|_| n += 1).nth(3).ok_or_else(|| {
                        exception("java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index 3 out of bounds for length {n}"))
                    })?;
                    let v = parseInt(&JStr::from(version)).map_err(|_| {
                        exception("java.lang.NumberFormatException", format!("For input string: \"{version}\""))
                    })?;
                    if v != 6 {
                        return Err(Failure(2, format!("Bad input: The file  contains version {version} tranches, but VQSLOD tranche parsing requires version 6")));
                    }
                }
                continue;
            }
            let mut values: Vec<_> = line.split(',').collect();
            while values.last() == Some(&"") { values.pop(); }
            if let Some(h) = &header {
                if h.len() != values.len() {
                    return Err(Failure(2, format!("File {raw} is malformed: Line had too few/many fields.  Header = {} vals {}. The line was: {line}", h.len(), values.len())));
                }
                // Neighboring VQSLOD cutoffs often describe the same calls.
                // Reuse only previously validated, byte-identical fields in
                // the standard header order. filterName must be present but
                // its value is not used. Always parse the new cutoff first.
                if let Some(last) = previous.as_mut() {
                    let key = [values[1], values[2], values[3], values[4], values[7], values[8], values[9]];
                    if let Some(prior) = rows.last().filter(|_| last.iter().zip(key).all(|(s, v)| s == v)) {
                        rows.push(Tranche {
                            minVQSLod: parseDouble(values[5], "minVQSLod")?,
                            ..prior.clone()
                        });
                        continue;
                    }
                    for (s, v) in last.iter_mut().zip(key) {
                        v.clone_into(s);
                    }
                }
                let bindings = h.iter().map(String::as_str).zip(values).collect();
                rows.push(parseTranche(&bindings)?);
            } else {
                if values.len() != 11 {
                    return Err(Failure(2, format!("File {raw} is malformed: Expected 11 elements in header line {line}")));
                }
                if values == ["requestedVQSLOD", "numKnown", "numNovel", "knownTiTv",
                    "novelTiTv", "minVQSLod", "filterName", "model", "accessibleTruthSites",
                    "callsAtTruthSites", "truthSensitivity"]
                {
                    previous = Some(Default::default());
                }
                header = Some(values.into_iter().map(str::to_owned).collect());
            }
        }
    }
    rows.sort_by_key(|t| t.callsAtTruthSites);
    Ok(rows)
}

pub(crate) fn mergeAndConvertTranches(
    groups: &BTreeMap<Lod, Vec<Tranche>>,
    levels: &mut [f64],
) -> HtsResult<Vec<TruthSensitivityTranche>> {
    mergeAndConvertTranchesWith(
        groups, levels,
        |_| Failure(3, format!("java.util.NoSuchElementException\nRust source: {}", file!())),
        |ts, row, _| TruthSensitivityTranche::fromTranche(ts, row),
    )
}
