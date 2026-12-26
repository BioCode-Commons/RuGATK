//! PedReader.java for the six fields accepted by CalculateGenotypePosteriors.
#![allow(non_snake_case)]
use super::{Affection, Sample, SampleDB, Sex};
use crate::{failure::HtsResult, variant_walker::native::user};

fn maybeMissing(field: &str) -> Option<String> {
    (!matches!(field, "-9" | "0")).then(|| field.to_owned())
}
fn determineSex(field: &str) -> Sex {
    match field { "1" => Sex::MALE, "2" => Sex::FEMALE, _ => Sex::UNKNOWN }
}
fn splitLines(input: &str) -> HtsResult<Vec<[&str; 6]>> {
    let mut rows = Vec::new();
    for line in input.split(['\r','\n']) {
        if line.starts_with('#') || line.trim_matches(|c| c <= ' ').is_empty() { continue; }
        // Java split("\\s+") retains the leading empty field but drops trailing empty fields.
        let first = line.starts_with(|c: char| c.is_ascii_whitespace() || c == '\u{b}');
        let fields = first.then_some("").into_iter().chain(line
            .split(|c: char| c.is_ascii_whitespace() || c == '\u{b}')
            .filter(|s| !s.is_empty())).collect::<Vec<_>>();
        rows.push(fields.try_into().map_err(|_| user(format!(
            "Bad PED line {}: wrong number of fields", rows.len() + 1)))?);
    }
    Ok(rows)
}
fn isQT(rows: &[[&str; 6]]) -> bool {
    rows.iter().any(|r| !matches!(r[5], "-9" | "0" | "1" | "2"))
}

pub(super) fn parse(input: &str, database: &mut SampleDB) -> HtsResult<()> {
    let rows = splitLines(input)?;
    let qt = isQT(&rows);
    for &[family, id, dad, mom, sex, phenotype] in &rows {
        let affection = match phenotype {
            "-9" => Affection::UNKNOWN,
            _ if qt => Affection::OTHER,
            "1" => Affection::UNAFFECTED,
            "2" => Affection::AFFECTED,
            _ => Affection::UNKNOWN,
        };
        database.addSample(Sample {
            id: id.to_owned(), familyID: maybeMissing(family), paternalID: maybeMissing(dad),
            maternalID: maybeMissing(mom), sex: determineSex(sex), affection,
        })?;
    }
    // Parents named by a child but absent as rows are added after all explicit rows.
    for [family, _, dad, mom, _, _] in rows {
        for (id, sex) in [(dad, Sex::MALE), (mom, Sex::FEMALE)] {
            if let Some(id) = maybeMissing(id) {
                if database.getSample(&id).is_none() {
                    database.addSample(Sample {
                        id, familyID: maybeMissing(family), paternalID: None, maternalID: None,
                        sex, affection: Affection::UNKNOWN,
                    })?;
                }
            }
        }
    }
    Ok(())
}
