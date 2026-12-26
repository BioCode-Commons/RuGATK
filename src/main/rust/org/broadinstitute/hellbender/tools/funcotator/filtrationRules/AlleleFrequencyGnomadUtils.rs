use super::{exception, HtsResult, Transcript};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

const SUBPOP_SUFFIXES: &[&str] = &[
    "afr",
    "afr_female",
    "afr_male",
    "amr",
    "amr_female",
    "amr_male",
    "asj",
    "asj_female",
    "asj_male",
    "eas",
    "eas_female",
    "eas_jpn",
    "eas_kor",
    "eas_male",
    "eas_oea",
    "female",
    "fin",
    "fin_female",
    "fin_male",
    "male",
    "nfe",
    "nfe_bgr",
    "nfe_est",
    "nfe_female",
    "nfe_male",
    "nfe_nwe",
    "nfe_onf",
    "nfe_seu",
    "nfe_swe",
    "oth",
    "oth_female",
    "oth_male",
    "popmax",
    "raw",
    "sas",
    "sas_female",
    "sas_male",
];

pub(super) fn datasetsPresent(entries: &Transcript<'_>) -> [Option<&'static str>; 2] {
    [
        ("gnomAD_genome_FILTER", "gnomAD_genome_AF_"),
        ("gnomAD_exome_FILTER", "gnomAD_exome_AF_"),
    ]
    .map(|(key, prefix)| {
        let mut found = false;
        for (name, value) in entries {
            if *name == key {
                if value == "PASS" {
                    return Some(prefix);
                }
                found = true;
            }
        }
        (!found).then_some(prefix)
    })
}

pub(super) fn allFrequenciesFiltered(datasets: &[Option<&str>; 2]) -> bool {
    datasets.iter().all(Option::is_none)
}

pub(super) fn getMaxMinorAlleleFreq(
    entries: &Transcript<'_>,
    datasets: &[Option<&str>; 2],
) -> HtsResult<f64> {
    let mut max: Option<f64> = None;
    for prefix in datasets.iter().flatten() {
        if !entries.iter().any(|(k, _)| k.starts_with(prefix)) {
            continue;
        }
        for suffix in SUBPOP_SUFFIXES {
            for (_, v) in entries
                .iter()
                .filter(|(k, _)| k.strip_prefix(prefix) == Some(*suffix))
            {
                let f = parseDouble(&JStr::from(v.as_ref())).map_err(|_| {
                    exception(
                        "java.lang.NumberFormatException",
                        format!("For input string: \"{v}\""),
                    )
                })?;
                // DoubleStream.max propagates NaN and still parses all later values.
                max = Some(max.map_or(f, |m| {
                    if m.is_nan() || f.is_nan() {
                        f64::NAN
                    } else {
                        m.max(f)
                    }
                }));
            }
        }
    }
    Ok(max.unwrap_or(0.0))
}
