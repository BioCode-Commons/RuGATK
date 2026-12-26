use super::Transcript;
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};

const EXAC_SUB_POPULATIONS: [&str; 7] = ["AFR", "AMR", "EAS", "FIN", "NFE", "OTH", "SAS"];

pub(super) fn getMaxMinorAlleleFreq(entries: &Transcript<'_>) -> f64 {
    let mut max: Option<f64> = None;
    for (key, count) in entries {
        let Some(group) = key
            .strip_prefix("ExAC_AC_")
            .filter(|name| EXAC_SUB_POPULATIONS.contains(name))
        else {
            continue;
        };
        let number = entries
            .iter()
            .find(|(k, _)| k.strip_prefix("ExAC_AN_") == Some(group))
            .map_or("0", |(_, v)| v.as_ref());
        let freq = match parseDouble(&JStr::from(count.as_ref())).and_then(|ac| {
            parseInt(&JStr::from(number)).map(|an| if an == 0 { 0.0 } else { ac / an as f64 })
        }) {
            Ok(f) => f,
            Err(e) => {
                if crate::command_line_program_native::warnEnabled() {
                    eprintln!("WARN  AlleleFrequencyExacUtils - Found an inconsistency in the funcotation annotations: {e}");
                }
                0.0
            }
        };
        if freq.is_nan() {
            return freq;
        }
        max = Some(max.map_or(freq, |v| v.max(freq)));
    }
    max.unwrap_or(0.0)
}
