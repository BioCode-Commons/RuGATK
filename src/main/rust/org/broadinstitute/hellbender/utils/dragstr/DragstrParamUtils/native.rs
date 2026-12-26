//! GATK's fixed-width, two-decimal DRAGstr parameter format.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals, dragstr_params::DragstrParams, failure::HtsResult,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
pub(crate) fn print(
    params: &DragstrParams,
    path: &Path,
    annotations: &[(&str, &str)],
) -> HtsResult<()> {
    let mut out = BufWriter::new(File::create(path).map_err(user)?);
    let rule = "#".repeat(92);
    writeln!(out, "{rule}\n# DragstrParams\n# -------------------------").map_err(user)?;
    for (name, value) in annotations {
        writeln!(out, "# {name} = {value}").map_err(user)?;
    }
    writeln!(out, "{rule}").map_err(user)?;
    let row = |values: Vec<String>| values.join("  ");
    writeln!(
        out,
        "{}",
        row((1..=params.maximumRepeats())
            .map(|i| format!("{i:>5}"))
            .collect())
    )
    .map_err(user)?;
    for (name, get) in [
        (
            "GOP",
            DragstrParams::gop as fn(&DragstrParams, i32, i32) -> HtsResult<f64>,
        ),
        ("GCP", DragstrParams::gcp),
        ("API", DragstrParams::api),
    ] {
        writeln!(out, "{name}:").map_err(user)?;
        for p in 1..=params.maximumPeriod() {
            let values = (1..=params.maximumRepeats())
                .map(|r| Ok(format!("{:>5}", formatTwoDecimals(get(params, p, r)?))))
                .collect::<HtsResult<Vec<_>>>()?;
            writeln!(out, "{}", row(values)).map_err(user)?;
        }
    }
    out.flush().map_err(user)
}
