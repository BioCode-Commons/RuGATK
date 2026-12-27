//! GATK's fixed-width, two-decimal DRAGstr parameter format.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals, dragstr_params::DragstrParams, failure::HtsResult,
    int_to_double_bi_function::IntToDoubleBiFunction,
    variant_walker::native::user,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
pub(crate) fn print(
    params: &DragstrParams,
    path: &Path,
    annotations: &[(&str, &str)],
) -> HtsResult<()> {
    let mut out = BufWriter::new(File::create(path).map_err(user)?);
    let rule = "#".repeat(92);
    writeln!(out, "{rule}\n# DragstrParams\n# -------------------------").map_err(user)?;
    for (name, value) in annotations {
        writeln!(out, "# {name} = {value}").map_err(user)?;
    }
    writeln!(out, "{rule}").map_err(user)?;
    let row = |values: Vec<String>| values.join("  ");
    writeln!(
        out,
        "{}",
        row((1..=params.maximumRepeats())
            .map(|i| format!("{i:>5}"))
            .collect())
    )
    .map_err(user)?;
    printTable(&mut out, "GOP", params, |p, r| params.gop(p, r))?;
    printTable(&mut out, "GCP", params, |p, r| params.gcp(p, r))?;
    printTable(&mut out, "API", params, |p, r| params.api(p, r))?;
    out.flush().map_err(user)
}

fn printTable(
    out: &mut impl Write,
    name: &str,
    params: &DragstrParams,
    mut func: impl IntToDoubleBiFunction<i32, HtsResult<f64>>,
) -> HtsResult<()> {
    writeln!(out, "{name}:").map_err(user)?;
    for p in 1..=params.maximumPeriod() {
        for r in 1..=params.maximumRepeats() {
            if r > 1 {
                out.write_all(b"  ").map_err(user)?;
            }
            let value = formatTwoDecimals(func.apply(p, r)?);
            write!(out, "{value:>5}").map_err(user)?;
        }
        writeln!(out).map_err(user)?;
    }
    Ok(())
}
use crate::failure::Failure;
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};
use std::collections::HashMap;
type Matrix = Vec<Vec<f64>>;

fn bad(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Bad input: {message}"))
}

// java.util.regex.Pattern's default \s is ASCII and also includes vertical tab.
// String.split retains one leading empty field and discards trailing ones.
fn split(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return vec![""];
    }
    let space = |c: char| c.is_ascii_whitespace() || c == '\u{b}';
    let mut fields = Vec::new();
    if line.starts_with(space) && !line.trim_matches(space).is_empty() {
        fields.push("");
    }
    fields.extend(line.split(space).filter(|v| !v.is_empty()));
    fields
}
fn linesToMatrix(lines: &[String], expected: usize) -> HtsResult<Matrix> {
    let mut matrix = Vec::with_capacity(lines.len());
    for (i, line) in lines.iter().enumerate() {
        let parts = split(line);
        // This first check deliberately counts a leading empty field.
        if parts.len() < expected {
            return Err(bad("line has the wrong number of columns"));
        }
        let mut row = vec![0.0; expected];
        let mut k = 0;
        for (j, s) in parts.into_iter().enumerate() {
            if s.is_empty() {
                continue;
            }
            if k >= expected {
                return Err(bad("line has the wrong number of columns"));
            }
            let v = parseDouble(&JStr::from(s)).map_err(|_| {
                bad(format!(
                    "score is not a valid Phred value ({},{}) == {s}",
                    i + 1,
                    j + 1
                ))
            })?;
            if !v.is_finite() || v < 0.0 {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            row[k] = v;
            k += 1;
        }
        matrix.push(row);
    }
    Ok(matrix)
}

fn mandatoryMatrix(tables: &mut HashMap<String, Matrix>, name: &str) -> HtsResult<Matrix> {
    tables
        .remove(name)
        .ok_or_else(|| bad(format!("missing matrix {name}")))
}
use std::io::Read;

fn readError(name: &str, detail: impl std::fmt::Display) -> Failure {
    Failure(
        2,
        format!("Couldn't read file. Error was: {name} with exception: {detail}"),
    )
}
fn ioError(name: &str, e: std::io::Error) -> Failure {
    match e.kind() {
        std::io::ErrorKind::NotFound | std::io::ErrorKind::PermissionDenied => {
            readError(name, name)
        }
        _ => {
            let detail = e.to_string();
            readError(name, detail.split(" (os error ").next().unwrap_or(&detail))
        }
    }
}

// Files.newBufferedReader reads local UTF-8 text. Preserve readLine's CR,
// LF and CRLF handling even when the two bytes span different fills.
struct Lines<'a> {
    name: &'a str,
    file: File,
    block: [u8; 8192],
    begin: usize,
    end: usize,
    tail: usize,
    skip_lf: bool,
}
impl<'a> Lines<'a> {
    fn open(name: &'a str) -> HtsResult<Self> {
        let file = File::open(name).map_err(|e| ioError(name, e))?;
        Ok(Self {
            name,
            file,
            block: [0; 8192],
            begin: 0,
            end: 0,
            tail: 0,
            skip_lf: false,
        })
    }
    fn fill(&mut self) -> HtsResult<bool> {
        self.block.copy_within(self.end..self.end + self.tail, 0);
        let n = loop {
            match self.file.read(&mut self.block[self.tail..]) {
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                result => break result.map_err(|e| ioError(self.name, e))?,
            }
        };
        let size = n + self.tail;
        self.begin = 0;
        match std::str::from_utf8(&self.block[..size]) {
            Ok(_) => {
                self.end = size;
                self.tail = 0;
            }
            Err(e) if n != 0 && e.error_len().is_none() => {
                self.end = e.valid_up_to();
                self.tail = size - self.end;
            }
            Err(e) => {
                let n = e.error_len().unwrap_or(size - e.valid_up_to());
                return Err(readError(self.name, format!("Input length = {n}")));
            }
        }
        Ok(n != 0)
    }
    fn readLine(&mut self) -> HtsResult<Option<String>> {
        let mut line = String::new();
        loop {
            if self.begin == self.end && !self.fill()? {
                return Ok((!line.is_empty()).then_some(line));
            }
            let text = std::str::from_utf8(&self.block[self.begin..self.end])
                .map_err(|e| readError(self.name, e))?;
            if text.is_empty() {
                continue;
            }
            if self.skip_lf {
                self.skip_lf = false;
                if text.starts_with('\n') {
                    self.begin += 1;
                    continue;
                }
            }
            if let Some(end) = text.find(['\r', '\n']) {
                line.push_str(&text[..end]);
                self.begin += end + 1;
                self.skip_lf = text.as_bytes()[end] == b'\r';
                return Ok(Some(line));
            }
            line.push_str(text);
            self.begin = self.end;
        }
    }
}

/// Local GATKPath.toString() input. Absence means no supplied model.
pub fn parse(path: Option<&str>) -> HtsResult<Option<DragstrParams>> {
    path.map(|name| parseReader(&mut Lines::open(name)?, name))
        .transpose()
}

fn parseReader(reader: &mut Lines<'_>, name: &str) -> HtsResult<DragstrParams> {
    let header = loop {
        let line = reader.readLine()?.ok_or_else(|| {
            bad(format!(
                "there is no content in the dragstr-params file {name}"
            ))
        })?;
        if !line.starts_with('#') {
            break line;
        }
    };
    let repeats = split(&header)
        .into_iter()
        .filter(|s| !s.is_empty())
        .map(|s| parseInt(&JStr::from(s)).map_err(|_| bad("bad format for an integer")))
        .collect::<HtsResult<Vec<_>>>()?;
    if repeats.iter().enumerate().any(|(i, x)| *x != i as i32 + 1) {
        return Err(bad(format!("the DRAGstr parameter file header line must contain integers starting at 1 {repeats:?}")));
    }
    let first = reader
        .readLine()?
        .ok_or_else(|| bad("end of table list before expected"))?;
    let mut tableName = first.strip_suffix(':').unwrap_or(&first).to_owned();
    let mut tableLines = Vec::new();
    let mut tables = HashMap::new();
    while let Some(line) = reader.readLine()? {
        if line.is_empty() {
            return Err(Failure(
                3,
                "java.lang.StringIndexOutOfBoundsException: Index -1 out of bounds for length 0"
                    .into(),
            ));
        }
        if let Some(next) = line.strip_suffix(':') {
            tables.insert(tableName, linesToMatrix(&tableLines, repeats.len())?);
            tableName = next.to_owned();
            tableLines.clear();
        } else {
            tableLines.push(line);
        }
    }
    if tableName.is_empty() {
        return Err(bad("table with no name"));
    }
    tables.insert(tableName, linesToMatrix(&tableLines, repeats.len())?);
    let gop = mandatoryMatrix(&mut tables, "GOP")?;
    let gcp = mandatoryMatrix(&mut tables, "GCP")?;
    let api = mandatoryMatrix(&mut tables, "API")?;
    DragstrParams::of(
        gop.len() as i32,
        repeats.len() as i32,
        gop,
        gcp,
        api,
        name.to_owned(),
    )
}
