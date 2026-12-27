//! Compiled alias resolution for segment and gene-list columns.
//! The literal name is always queried before an alias. Store source slots,
//! not row values, so that a present empty field suppresses the default.
use super::locatable::{CONTIG_FIELD_NAME, END_FIELD_NAME, START_FIELD_NAME};
pub(super) struct AliasProvider<'a> {
    pub columns: &'a [&'a str],
    pub genes: bool,
    pub gencode: &'a str,
}
impl AliasProvider<'_> {
    fn findFieldNameInFuncotations(&self, key: &str) -> Option<usize> {
        let columns = self.columns;
        if let Some(i) = columns.iter().position(|v| *v == key) {
            return Some(i);
        }
        // Explicitly requested fields can also refer to the names before
        // TSV aliasing. A present but empty value suppresses the default.
        let orig = match key {
            CONTIG_FIELD_NAME => "chr",
            START_FIELD_NAME => "start",
            END_FIELD_NAME => "end",
            _ => key.strip_prefix(self.gencode).unwrap_or(key),
        };
        let alias = if self.genes {
            match orig {
                "Segment_Mean" => "segment_mean",
                "Sample" => "sample",
                "Segment_Call" => "segment_call",
                "Num_Probes" => "segment_num_probes",
                "chr" if key == CONTIG_FIELD_NAME => "segment_contig",
                "start" if key == START_FIELD_NAME => "segment_start",
                "end" if key == END_FIELD_NAME => "segment_end",
                "start_gene" | "start_exon" | "end_gene" | "end_exon" if orig != key => {
                    return columns
                        .iter()
                        .position(|v| v.strip_prefix("segment_") == Some(orig))
                }
                _ => return None,
            }
        } else if orig != key {
            orig
        } else {
            return None;
        };
        columns.iter().position(|v| *v == alias)
    }
    pub fn createColumnNameToFieldNameMap<'b>(
        &'b self,
        names: &'b [&'b str],
    ) -> impl Iterator<Item = (&'b str, Option<usize>)> + 'b {
        names
            .iter()
            .map(|&name| (name, self.findFieldNameInFuncotations(name)))
    }
}
