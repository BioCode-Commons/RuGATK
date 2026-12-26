//! Per-allele transcript groups for VCF table annotations.
use super::{exception, funcotator_utils::SHOULD_NEVER_REACH_HERE, HtsResult};
use std::borrow::Cow;
pub(super) type Transcript<'a> = Vec<(&'a str, Cow<'a, str>)>;
pub(super) type FuncotationMap<'a> = Vec<(Cow<'a, str>, Transcript<'a>)>;

pub(super) fn createAsAllTableFuncotationsFromVcf<'a>(
    transcriptFieldName: &str,
    keys: &[&'a str],
    attribute: &'a str,
) -> HtsResult<FuncotationMap<'a>> {
    let mut result: FuncotationMap<'a> = Vec::new();
    for raw in attribute.split("]#[").filter(|text| !text.is_empty()) {
        let mut values: Vec<_> = raw.split('|').map(Cow::Borrowed).collect();
        if values[0].starts_with('[') {
            let first = &mut values[0];
            *first = match first.strip_prefix('[') {
                Some(rest) if !rest.contains('[') => match first {
                    Cow::Borrowed(text) => Cow::Borrowed(&text[1..]),
                    _ => unreachable!(),
                },
                _ => Cow::Owned(first.replace('[', "")),
            };
        }
        if let Some(last) = values.last_mut().filter(|x| x.ends_with(']')) {
            *last = match last {
                Cow::Borrowed(text) if !text[..text.len() - 1].contains(']') => {
                    Cow::Borrowed(&text[..text.len() - 1])
                }
                _ => Cow::Owned(last.replace(']', "")),
            };
        }
        if values.len() != keys.len() {
            eprintln!("ERROR FuncotationMap - Keys:  {}", keys.join(", "));
            eprintln!("ERROR FuncotationMap - Values:  {}", values.join(", "));
            return Err(exception(
                SHOULD_NEVER_REACH_HERE,
                format!(
                    "Cannot parse the funcotation attribute.  Num values: {}   Num keys: {}",
                    values.len(),
                    keys.len()
                ),
            ));
        }
        let id = keys
            .iter()
            .position(|&k| k == transcriptFieldName)
            .map_or(Cow::Borrowed("no_transcript"), |i| values[i].clone());
        let fields = keys
            .iter()
            .copied()
            .zip(values)
            .filter(|(_, v)| !v.is_empty());
        if let Some((_, entries)) = result.iter_mut().find(|(name, _)| *name == id) {
            for pair in fields {
                if !entries.contains(&pair) {
                    entries.push(pair)
                }
            }
        } else {
            result.push((id, fields.collect()));
        }
    }
    Ok(result)
}
