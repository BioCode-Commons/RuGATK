//! RawGtCount reductions on gVCF INFO values.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::RAW_GENOTYPE_COUNT_KEY,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};

fn parseRawDataString(raw: &str) -> HtsResult<[i32; 3]> {
    let trimmed = raw.trim_matches(|c: char| c <= ' ');
    let unbracketed;
    let text = if trimmed.contains(['[', ']']) {
        unbracketed = trimmed.replace(['[', ']'], "");
        unbracketed.as_str()
    } else {
        trimmed
    };
    let mut parts = [""; 3];
    let mut size = usize::from(text.is_empty());
    for (i, part) in text.split(',').enumerate() {
        let field = if i == 0 {
            part
        } else {
            part.trim_start_matches(' ')
        };
        if !field.is_empty() {
            size = i + 1;
        }
        if let Some(slot) = parts.get_mut(i) {
            *slot = field;
        }
    }
    if size != 3 {
        return Err(Failure(2, format!(
            "Bad input: Raw value for {RAW_GENOTYPE_COUNT_KEY} has {size} values, expected 3. Annotation value is {raw}"
        )));
    }
    let parse = |text: &str| {
        text.parse::<i32>()
            .or_else(|_| integer::parseInt(&JStr::from(text)))
            .map_err(|_| {
                Failure(
                    2,
                    format!("Bad input: malformed {RAW_GENOTYPE_COUNT_KEY} annotation: {raw}"),
                )
            })
    };
    Ok([parse(parts[0])?, parse(parts[1])?, parse(parts[2])?])
}

pub fn combineRawData<'a>(rows: impl IntoIterator<Item = &'a str>) -> HtsResult<String> {
    let (mut het, mut homVar) = (0i32, 0i32);
    for raw in rows {
        let [_, h, v] = parseRawDataString(raw)?;
        het = het.wrapping_add(h);
        homVar = homVar.wrapping_add(v);
    }
    // Validate the first count but omit it, following makeRawAnnotationString.
    Ok(format!(".,{het},{homVar}"))
}
