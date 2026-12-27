//! A fixed set of table columns rendered in declaration order. The source
//! owns the header and ALT is already part of the containing variant row.
use crate::filter_funcotations::funcotator_utils::variants::sanitizeFuncotationFieldForVcf;
use std::collections::{BTreeMap, HashSet};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::funcotate_segments) enum Format {
    Vcf,
    Maf,
}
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
        format: Format,
    ) -> Self {
        let mut rendered = String::new();
        let mut first = true;
        for (name, value) in columns.iter().zip(values) {
            if excluded.contains(name.as_str()) {
                continue;
            }
            if !first {
                rendered.push(if format == Format::Vcf { '|' } else { '\t' });
            }
            first = false;
            let value = overrides.get(name).map_or(*value, String::as_str);
            match format {
                Format::Vcf => rendered.push_str(&sanitizeFuncotationFieldForVcf(value)),
                Format::Maf => {
                    // Preserve embedded pipes and commas. MAF resolves aliases
                    // before applying exclusion to the final column names.
                    if value.contains(['\t', '\n']) {
                        rendered.push_str(&crate::funcotate_segments::maf::sanitize(value))
                    } else {
                        rendered.push_str(value)
                    }
                }
            }
        }
        Self { rendered }
    }

    pub(in crate::funcotate_segments) fn render(&self) -> &str {
        &self.rendered
    }
}

/// A view into an existing MAF row. The schema resolves field offsets once,
/// and all alternate-allele and transcript rows share that immutable schema.
pub(in crate::funcotate_segments) struct TableSchema {
    name: String,
    fields: BTreeMap<String, usize>,
}
pub(in crate::funcotate_segments) struct TableRow<'a> {
    schema: &'a TableSchema,
    values: &'a [&'a str],
}

impl TableSchema {
    pub(in crate::funcotate_segments) fn new(name: &str, names: &[String], offset: usize) -> Self {
        Self {
            name: name.to_owned(),
            fields: names
                .iter()
                .enumerate()
                .map(|(i, s)| (s.clone(), offset + i))
                .collect(),
        }
    }
    pub(in crate::funcotate_segments) fn row<'a>(&'a self, values: &'a [&'a str]) -> TableRow<'a> {
        TableRow {
            schema: self,
            values,
        }
    }
}

impl super::funcotation::Funcotation for TableRow<'_> {
    fn getDataSourceName(&self) -> &str {
        &self.schema.name
    }
    fn getField(&self, fieldName: &str) -> Option<&str> {
        self.schema
            .fields
            .get(fieldName)
            .and_then(|&i| self.values.get(i).copied())
    }
}
