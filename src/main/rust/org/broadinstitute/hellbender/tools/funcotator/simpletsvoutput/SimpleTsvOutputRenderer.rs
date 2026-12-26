use super::{user, HtsResult};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub(super) const COLUMNS: [&str; 15] = [
    "alt_allele",
    "end_gene",
    "end",
    "start_gene",
    "Segment_Mean",
    "genes",
    "Sample",
    "start",
    "chr",
    "build",
    "Num_Probes",
    "start_exon",
    "end_exon",
    "ref_allele",
    "Segment_Call",
];
use super::genes::natural;
use std::collections::BTreeMap;
pub(super) struct Annotations {
    pub defaults: BTreeMap<String, String>,
    pub overrides: BTreeMap<String, String>,
    pub gencode: String,
}

enum Cell {
    Input(usize),
    Text(String),
}

pub(super) struct SimpleTsvOutputRenderer {
    output: BufWriter<File>,
    columns: Vec<Cell>,
}

impl SimpleTsvOutputRenderer {
    pub fn new(
        path: &Path,
        columns: &[&str],
        excluded: &[&str],
        annotations: &Annotations,
        genes: bool,
    ) -> HtsResult<Self> {
        // Alias selection and the fallback for each key are fixed at
        // initialization. Do not perform dictionary lookups per output row.
        let mut names = columns.to_vec();
        let mut extra = Vec::new();
        for key in annotations
            .defaults
            .keys()
            .chain(annotations.overrides.keys())
        {
            if !columns.contains(&key.as_str()) {
                extra.push(key.as_str());
            }
        }
        extra.sort_by(|a, b| natural(a, b));
        extra.dedup();
        names.extend(extra);
        names.retain(|k| !excluded.contains(k));
        if names.is_empty() {
            return Err(super::exception("java.lang.IllegalArgumentException","TSV output renderer has been configured to produce a blank file.  This is usually a user error.  Please check excluded columns."));
        }
        let source = |key: &str| -> Option<usize> {
            if let Some(i) = columns.iter().position(|v| *v == key) {
                return Some(i);
            }
            // Explicitly requested fields can also refer to the names before
            // TSV aliasing. A present but empty value suppresses the default.
            let orig = match key {
                "CONTIG" => "chr",
                "START" => "start",
                "END" => "end",
                _ => key.strip_prefix(&annotations.gencode).unwrap_or(key),
            };
            let alias = if genes {
                match orig {
                    "Segment_Mean" => "segment_mean",
                    "Sample" => "sample",
                    "Segment_Call" => "segment_call",
                    "Num_Probes" => "segment_num_probes",
                    "chr" if key == "CONTIG" => "segment_contig",
                    "start" if key == "START" => "segment_start",
                    "end" if key == "END" => "segment_end",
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
        };
        let mut plan = Vec::with_capacity(names.len());
        for &name in &names {
            plan.push(if let Some(value) = annotations.overrides.get(name) {
                Cell::Text(value.clone())
            } else if let Some(index) = source(name) {
                Cell::Input(index)
            } else {
                Cell::Text(
                    annotations
                        .defaults
                        .get(name)
                        .cloned()
                        .unwrap_or_else(|| "__UNKNOWN__".into()),
                )
            });
        }
        let mut output = BufWriter::new(File::create(path).map_err(user)?);
        writeln!(output, "{}", names.join("\t")).map_err(user)?;
        Ok(Self {
            output,
            columns: plan,
        })
    }
    pub fn write(&mut self, values: &[&str]) -> HtsResult<()> {
        for (i, column) in self.columns.iter().enumerate() {
            if i != 0 {
                self.output.write_all(b"\t").map_err(user)?;
            }
            let value = match column {
                Cell::Input(j) => values[*j],
                Cell::Text(s) => s.as_str(),
            };
            self.output.write_all(value.as_bytes()).map_err(user)?;
        }
        self.output.write_all(b"\n").map_err(user)
    }
    pub fn close(mut self) -> HtsResult<()> {
        self.output.flush().map_err(user)
    }
}
