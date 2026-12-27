//! Streaming ZIP32 archive for local HaplotypeCaller off-ramps.
#![allow(non_snake_case)]
use crate::{
    ramp_base::{RampBase, Type},
    simple_interval::SimpleInterval,
    zip_utils::ZipOutputStream,
};
use std::{
    collections::HashSet,
    fs::{self, File},
    io::{self, Read, Write},
    path::Path,
};

pub struct OffRampBase {
    base: RampBase,
    outputZip: ZipOutputStream,
    entries: HashSet<String>,
}
impl OffRampBase {
    pub fn new(filename: &Path) -> io::Result<Self> {
        let base = RampBase::new(filename, Type::OffRamp);
        if let Some(dir) = base.file.parent() {
            fs::create_dir_all(dir)?;
        }
        let outputZip = ZipOutputStream::new(File::create(&base.file)?);
        Ok(Self {
            base,
            outputZip,
            entries: HashSet::new(),
        })
    }

    pub fn getType(&self) -> Type {
        self.base.getType()
    }

    pub fn addEntry(
        &mut self,
        loc: Option<&SimpleInterval>,
        name: &str,
        input: impl Read,
    ) -> io::Result<()> {
        let path = match loc {
            Some(region) => format!("{}/{}", RampBase::getLocFilenameSuffix(region), name),
            None => name.to_owned(),
        };
        if !self.entries.insert(path.clone()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate entry: {path}"),
            ));
        }
        self.outputZip.addEntry(&path, input)
    }

    /// The concrete ramp supplies JSONObject.toString(2) for its schema.
    /// This entry is always last, even for an otherwise empty archive.
    pub fn close(mut self, info: &str) -> io::Result<()> {
        self.addEntry(None, "info.json", info.as_bytes())?;
        self.outputZip.close()
    }
}

/// Values used by the local ramp metadata schema. org.json.JSONObject
/// iterates the keys of a JDK HashMap. Preserve both that iteration order
/// and its compact formatting of empty and singleton containers.
pub enum Info {
    Text(String),
    Number(i32),
    Object(Vec<(String, Info)>),
    Array(Vec<Info>),
}
impl Info {
    pub(crate) fn toString2(&self) -> io::Result<String> {
        let mut out = String::new();
        self.write(&mut out, 0)?;
        Ok(out)
    }

    fn quote(out: &mut String, text: &str) {
        use std::fmt::Write;
        out.push('"');
        let mut previous = None;
        for c in text.chars() {
            match c {
                '"' | '\\' => {
                    out.push('\\');
                    out.push(c);
                }
                '/' if previous == Some('<') => out.push_str("\\/"),
                '\u{8}' => out.push_str("\\b"),
                '\t' => out.push_str("\\t"),
                '\n' => out.push_str("\\n"),
                '\u{c}' => out.push_str("\\f"),
                '\r' => out.push_str("\\r"),
                '\u{0}'..='\u{1f}' | '\u{80}'..='\u{9f}' | '\u{2000}'..='\u{20ff}' => {
                    write!(out, "\\u{:04x}", u32::from(c)).unwrap()
                }
                _ => out.push(c),
            }
            previous = Some(c);
        }
        out.push('"');
    }

    fn write(&self, out: &mut String, indent: usize) -> io::Result<()> {
        use rupicard_jdk::java::util::hash_map::HashMap;
        let unsupported = |e| io::Error::new(io::ErrorKind::Unsupported, format!("ramp keys: {e}"));
        let entries = match self {
            Self::Text(t) => {
                Self::quote(out, t);
                return Ok(());
            }
            Self::Number(n) => {
                out.push_str(&n.to_string());
                return Ok(());
            }
            Self::Object(values) => {
                let mut keys = HashMap::new();
                for (index, (key, _)) in values.iter().enumerate() {
                    keys.put(key.clone(), index).map_err(unsupported)?;
                }
                let rows = keys
                    .values()
                    .map_err(unsupported)?
                    .map(|&i| (Some(values[i].0.as_str()), &values[i].1))
                    .collect::<Vec<_>>();
                rows
            }
            Self::Array(values) => values.iter().map(|v| (None, v)).collect(),
        };
        let (open, close) = if matches!(self, Self::Object(_)) {
            ('{', '}')
        } else {
            ('[', ']')
        };
        out.push(open);
        let multi = entries.len() > 1;
        let childIndent = if multi { indent + 2 } else { indent };
        for (i, (key, v)) in entries.into_iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            if multi {
                out.push('\n');
                out.extend(std::iter::repeat_n(' ', childIndent));
            }
            if let Some(k) = key {
                Self::quote(out, k);
                out.push_str(": ");
            }
            v.write(out, childIndent)?;
        }
        if multi {
            out.push('\n');
            out.extend(std::iter::repeat_n(' ', indent));
        }
        out.push(close);
        Ok(())
    }
}

impl OffRampBase {
    pub(crate) fn addHaplotypes(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
        value: &[crate::haplotype_native::Haplotype],
    ) -> io::Result<()> {
        use rupicard_jdk::java::lang::double;
        let mut csv = Vec::new();
        writeln!(
            csv,
            "contig,start,end,ref,cigar,bases,score,alignmentStartHapwrtRef"
        )?;
        for h in value {
            let span = h.getGenomeLocation().ok_or(io::ErrorKind::InvalidInput)?;
            write!(
                csv,
                "{},{},{},{},",
                span.getContig(),
                span.getStart(),
                span.getEnd(),
                u8::from(h.isReference())
            )?;
            let cigar = h.getCigar().ok_or(io::ErrorKind::InvalidInput)?;
            if cigar.is_empty() {
                csv.push(b'*');
            }
            for e in cigar {
                write!(csv, "{}{}", e.length, char::from(e.operator))?;
            }
            csv.push(b',');
            csv.extend_from_slice(h.getBases());
            writeln!(
                csv,
                ",{},{}",
                double::toString(h.getScore()),
                h.getAlignmentStartHapwrtRef()
            )?;
        }
        self.addEntry(Some(loc), name, csv.as_slice())
    }

    /// OffRampBase.addInfo interprets dots even within a sample name.
    /// JSONObject.put replaces an existing leaf and retains its key order.
    pub(crate) fn addInfo(info: &mut Info, name: &str, value: Info) -> io::Result<()> {
        let mut parent = info;
        let mut tokens = name.trim_end_matches('.').split('.').peekable();
        let mut depth = 0;
        while let Some(token) = tokens.next() {
            depth += 1;
            if depth > 512 {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "Ramp metadata nesting exceeds the local JSON limit",
                ));
            }
            let Info::Object(entries) = parent else {
                return Err(io::ErrorKind::InvalidData.into());
            };
            let existing = entries.iter().position(|(key, _)| key == token);
            if tokens.peek().is_none() {
                if let Some(i) = existing {
                    entries[i].1 = value;
                } else {
                    entries.push((token.into(), value));
                }
                return Ok(());
            }
            let i = existing.unwrap_or_else(|| {
                entries.push((token.into(), Info::Object(Vec::new())));
                entries.len() - 1
            });
            parent = &mut entries[i].1;
        }
        Err(io::ErrorKind::InvalidInput.into())
    }
}
