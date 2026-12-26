//! TruthSensitivityTranche.readTranches for the version 5 ApplyVQSR table.
#![allow(non_snake_case)]
use super::TruthSensitivityTranche;
use crate::{
    failure::HtsResult,
    queryname_sam::exception,
    tranche::{doubleCompare, native::*, Bindings, Tranche},
    variant_recalibrator_argument_collection::Mode,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
};
use std::io::{BufRead, BufReader};

pub(crate) struct NamedTranche {
    pub(crate) tranche: TruthSensitivityTranche,
    pub(crate) name: String,
    pub(crate) model: Mode,
}

fn parseTranche(bindings: &Bindings) -> HtsResult<NamedTranche> {
    let ts = getRequiredDouble(bindings, "targetTruthSensitivity")?;
    let row = Tranche {
        minVQSLod: getRequiredDouble(bindings, "minVQSLod")?,
        numKnown: i64::from(getOptionalInteger(bindings, "numKnown", -1)?),
        knownTiTv: getOptionalDouble(bindings, "knownTiTv", -1.0)?,
        numNovel: i64::from(getRequiredInteger(bindings, "numNovel")?),
        novelTiTv: getRequiredDouble(bindings, "novelTiTv")?,
        accessibleTruthSites: getOptionalInteger(bindings, "accessibleTruthSites", -1)?,
        callsAtTruthSites: getOptionalInteger(bindings, "callsAtTruthSites", -1)?,
    };
    let model = bindings
        .get("model")
        .ok_or_else(|| exception("java.lang.NullPointerException", "Name is null"))?;
    let model=Mode::valueOf(model).ok_or_else(||exception("java.lang.IllegalArgumentException",format!(
        "No enum constant org.broadinstitute.hellbender.tools.walkers.vqsr.VariantRecalibratorArgumentCollection.Mode.{model}")))?;
    let name = bindings.get("filterName").copied();
    row.validate(name)?;
    let tranche = TruthSensitivityTranche::fromTranche(ts, &row)?;
    Ok(NamedTranche {
        tranche,
        name: name.unwrap().to_owned(),
        model,
    })
}

pub(crate) fn readTranches(raw: &str) -> HtsResult<Vec<NamedTranche>> {
    let input = HtsPath::new(raw).map_err(user)?;
    let stream = IOUtil::openFileForReading(input.toPath().map_err(user)?).map_err(|_| {
        user(format!(
            "Couldn't read file {raw}. Error was: Can't read tranches file"
        ))
    })?;
    let mut header: Option<Vec<String>> = None;
    let mut lines = Vec::new();
    // XReadLines uses BufferedReader.readLine, String.trim and skips blanks.
    let mut reader = BufReader::new(stream);
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| exception("java.io.UncheckedIOException", e))?
            == 0
        {
            break;
        }
        let raw_line = String::from_utf8_lossy(&buf);
        for line in raw_line.split('\r') {
            let line = line.trim_matches(|c| c <= ' ');
            if line.is_empty() {
                continue;
            }
            if line.starts_with('#') {
                continue;
            }
            let mut values: Vec<_> = line.split(',').collect();
            while values.last() == Some(&"") {
                values.pop();
            }
            if let Some(h) = &header {
                if h.len() != values.len() {
                    return Err(user(format!("File {raw} is malformed: Line had too few/many fields.  Header = {} vals {}. The line was: {line}",h.len(),values.len())));
                }
                lines.push(parseTranche(
                    &h.iter().map(String::as_str).zip(values).collect(),
                )?);
            } else {
                if values.len() != 11 {
                    return Err(user(format!(
                        "File {raw} is malformed: Expected 11 elements in header line {line}"
                    )));
                }
                header = Some(values.into_iter().map(str::to_owned).collect());
            }
        }
    }
    lines.sort_by(|a, b| {
        doubleCompare(
            a.tranche.targetTruthSensitivity,
            b.tranche.targetTruthSensitivity,
        )
    });
    Ok(lines)
}
