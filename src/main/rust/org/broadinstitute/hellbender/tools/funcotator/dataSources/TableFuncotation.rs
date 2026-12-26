//! A fixed set of table columns rendered in declaration order. The source
//! owns the header and ALT is already part of the containing variant row.
use crate::filter_funcotations::funcotator_utils::variants::sanitizeFuncotationFieldForVcf;
use std::collections::{BTreeMap, HashSet};

pub(in crate::funcotate_segments) struct TableFuncotation {
    rendered: String,
}

impl TableFuncotation {
    /// Exclusion affects serialization, never lookup of the row key.
    /// Shared table entries are invariant across alleles and transcripts.
    pub(super) fn create(
        columns: &[String],
        values: &[&str],
        overrides: &BTreeMap<String, String>,
        excluded: &HashSet<&str>,
    ) -> Self {
        let mut rendered = String::new();
        let mut first = true;
        for (name, value) in columns.iter().zip(values) {
            if excluded.contains(name.as_str()) {
                continue;
            }
            if !first {
                rendered.push('|');
            }
            first = false;
            let value = overrides.get(name).map_or(*value, String::as_str);
            rendered.push_str(&sanitizeFuncotationFieldForVcf(value));
        }
        Self { rendered }
    }

    pub(in crate::funcotate_segments) fn render(&self) -> &str {
        &self.rendered
    }
}
