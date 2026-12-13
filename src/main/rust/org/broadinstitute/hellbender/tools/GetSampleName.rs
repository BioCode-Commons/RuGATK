//! Sample names from read group metadata, following tools/GetSampleName.java.

use noodles_sam::header::record::value::map::read_group::tag::SAMPLE;
use std::{collections::HashSet, fmt::Write, fs};

fn encode_name(name: &str) -> String {
    let mut encoded = String::new();
    for byte in name.bytes() {
        match byte {
            b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'*' => {
                encoded.push(char::from(byte))
            }
            b' ' => encoded.push('+'),
            _ => write!(encoded, "%{byte:02X}").expect("writing to a String"),
        }
    }
    encoded
}

pub fn run(args: &[String]) -> Result<(), String> {
    let mut encode = false;
    let mut common = Vec::new();
    let mut args = args.iter().peekable();
    while let Some(arg) = args.next() {
        if matches!(arg.as_str(), "--use-url-encoding" | "-encode") {
            encode = match args.peek().map(|s| s.as_str()) {
                Some("false") | Some("true") => args.next().is_some_and(|v| v == "true"),
                _ => true,
            };
        } else {
            common.push(arg.clone());
        }
    }
    let (header, output) = crate::read_walker::header_and_output(&common)?;
    let mut seen = HashSet::new();
    let mut names = Vec::new();
    for group in header.read_groups().values() {
        let name = group.other_fields().get(&SAMPLE).map(|s| s.as_slice());
        if seen.insert(name) {
            let name = match name {
                Some(bytes) => std::str::from_utf8(bytes).map_err(|err| err.to_string())?,
                None if encode => return Err("Cannot URL-encode a missing sample name".into()),
                None => "null",
            };
            names.push(if encode {
                encode_name(name)
            } else {
                name.to_owned()
            });
        }
    }
    if names.is_empty() {
        return Err("The given bam input has no sample names".into());
    }
    fs::write(output, names.join("\n")).map_err(|err| format!("{output}: {err}"))
}
