//! MAF output for the single alternate allele in each annotated segment.
#[path = "MafOutputRendererConstants.rs"]
mod constants;
use self::constants::{DEFAULT_FIELDS, OUTPUT_FIELD_NAME_MAP};
use super::{
    engine::GENCODE_FIELDS,
    options::*,
    render::{ordered_keys, META_FIELDS, SOURCE_FIELDS},
    simple::Annotations,
    user, HtsResult, ParsedArguments,
};
use crate::variant_walker_base_native::internal;
use ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

enum Value {
    Literal(String),
    Segment(usize),
}
pub(super) struct MafOutputRenderer {
    writer: BufWriter<File>,
    columns: Vec<(String, Value)>,
    manual: Vec<String>,
    prefix: String,
    source: String,
    hasWrittenHeader: bool,
}
fn put(entries: &mut Vec<(String, Value)>, name: &str, value: Value) {
    if let Some(slot) = entries.iter_mut().find(|x| x.0 == name) {
        slot.1 = value;
    } else {
        entries.push((name.to_owned(), value));
    }
}
fn aliases(key: &str) -> impl Iterator<Item = &'static str> + '_ {
    OUTPUT_FIELD_NAME_MAP
        .iter()
        .filter_map(move |&(out, fields)| fields.contains(&key).then_some(out))
}
fn sanitize(value: &str) -> String {
    value.replace('\t', "_%09_").replace('\n', "_%0A_")
}
fn stamp() -> HtsResult<String> {
    let date = rupicard_jdk::java::util::date::now_string();
    let parts: Vec<_> = date.split_ascii_whitespace().collect();
    let [_, _, day, time, _, year] = parts.as_slice() else {
        return Err(internal("Invalid system date"));
    };
    let mut clock = time.split(':');
    let h = clock.next().unwrap_or("").parse::<u8>().map_err(internal)?;
    let minute = clock.next().ok_or_else(|| internal("Missing minutes"))?;
    let second = clock.next().ok_or_else(|| internal("Missing seconds"))?;
    // GATK uses yyyymmdd'T'hhmmss: both lowercase mm runs are minutes.
    Ok(format!(
        "{year}{minute}{day}T{:02}{minute}{second}",
        (h + 11) % 12 + 1
    ))
}
impl MafOutputRenderer {
    pub fn new(
        args: &ParsedArguments<'_>,
        path: &str,
        mut lines: Vec<VCFMetadataLine>,
        source: &str,
        exclude: &[&str],
        a: Annotations,
    ) -> HtsResult<Self> {
        let mut columns: Vec<(String, Value)> = DEFAULT_FIELDS
            .iter()
            .map(|&name| {
                let default = match name {
                    "Strand" => "+",
                    "tumor_f" | "t_alt_count" | "t_ref_count" | "n_alt_count" | "n_ref_count" => "",
                    _ => "__UNKNOWN__",
                };
                (name.to_owned(), Value::Literal(default.to_owned()))
            })
            .collect();
        for field in GENCODE_FIELDS {
            let key = format!("{}{field}", a.gencode);
            if aliases(&key).next().is_none() {
                put(&mut columns, &key, Value::Literal("__UNKNOWN__".into()));
            }
        }
        let mut manual = Vec::new();
        for key in ordered_keys(args, ANNOTATION_DEFAULTS_LONG_NAME) {
            let Some(value) = a.defaults.get(key) else {
                continue;
            };
            if let Some(pair) = columns.iter_mut().find(|p| p.0 == key) {
                pair.1 = Value::Literal(value.clone());
                continue;
            }
            let mut found = false;
            for target in aliases(key) {
                put(&mut columns, target, Value::Literal(value.clone()));
                found = true;
            }
            if !found && !manual.iter().any(|k| k == key) {
                manual.push(key.to_string());
            }
        }
        for key in ["Score", "BAM_File"] {
            put(&mut columns, key, Value::Literal("NA".into()));
        }
        let mut extras = Vec::new();
        for (i, field) in SOURCE_FIELDS.iter().enumerate() {
            put(
                &mut extras,
                &format!("{}{field}", a.gencode),
                Value::Segment(i),
            );
        }
        for (i, field) in META_FIELDS.iter().enumerate() {
            put(&mut extras, field, Value::Segment(SOURCE_FIELDS.len() + i));
        }
        for key in ordered_keys(args, ANNOTATION_OVERRIDES_LONG_NAME) {
            if let Some(v) = a.overrides.get(key) {
                put(&mut extras, key, Value::Literal(v.clone()));
            }
        }
        for &(key, names) in OUTPUT_FIELD_NAME_MAP {
            if let Some(i) = names
                .iter()
                .find_map(|&field| extras.iter().position(|e| e.0 == field))
            {
                put(&mut columns, key, extras.remove(i).1);
            }
        }
        for (key, value) in extras {
            put(&mut columns, &key, value);
        }
        columns.retain(|(name, _)| !exclude.contains(&name.as_str()));
        for (name, value) in &mut columns {
            if let Value::Literal(v) = value {
                if name == "Chromosome" && v == "chrM" {
                    *v = "MT".into();
                }
                *v = sanitize(v);
            }
        }
        let mut prefix = String::from("#version 2.4\n##\n## fileformat=VCFv4.2\n");
        // GATKVariantContextUtils supplies a Java HashSet containing the
        // source and command line. FuncotatorEngine preserves its order in
        // the LinkedHashSet given to the MAF renderer.
        lines.sort_by_key(|line| {
            let hash = line.hashCode() as u32;
            (hash ^ (hash >> 16)) & 15
        });
        for line in lines {
            prefix.push_str("## ");
            prefix.push_str(&line.toString().map_err(internal)?);
            prefix.push('\n');
        }
        Ok(Self {
            writer: BufWriter::new(File::create(path).map_err(user)?),
            columns,
            manual,
            prefix,
            source: source.to_owned(),
            hasWrittenHeader: false,
        })
    }
    fn writeHeader(&mut self) -> HtsResult<()> {
        writeln!(
            self.writer,
            "{}##  Funcotator 4.7.0.0 | Date {} | {}",
            self.prefix,
            stamp()?,
            self.source
        )
        .map_err(user)?;
        let names = self
            .columns
            .iter()
            .map(|c| c.0.as_str())
            .chain(self.manual.iter().map(String::as_str))
            .collect::<Vec<_>>();
        writeln!(self.writer, "{}", names.join("\t")).map_err(user)?;
        self.hasWrittenHeader = true;
        Ok(())
    }
    pub fn write(&mut self, fields: &[&str; 12]) -> HtsResult<()> {
        if !self.hasWrittenHeader {
            self.writeHeader()?;
        }
        for (i, (_, entry)) in self.columns.iter().enumerate() {
            if i != 0 {
                self.writer.write_all(b"\t").map_err(user)?;
            }
            let value = match entry {
                Value::Literal(s) => s.as_str(),
                Value::Segment(j) => fields[*j],
            };
            if value.contains(['\t', '\n']) {
                self.writer
                    .write_all(sanitize(value).as_bytes())
                    .map_err(user)?;
            } else {
                self.writer.write_all(value.as_bytes()).map_err(user)?;
            }
        }
        self.writer.write_all(b"\n").map_err(user)
    }
    pub fn close(mut self) -> HtsResult<()> {
        if !self.hasWrittenHeader {
            self.columns
                .retain(|(_, value)| matches!(value, Value::Literal(_)));
            self.writeHeader()?;
        }
        self.writer.flush().map_err(user)
    }
}
