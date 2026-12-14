//! Sample names from read group metadata, following tools/GetSampleName.java.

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
    execute(args).map_err(|e| e.1)
}
pub(crate) fn execute(args: &[String]) -> crate::reference_types::HtsResult<()> {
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
    for sample in &header.samples {
        let name = sample.as_deref();
        if seen.insert(name) {
            let name = match name {
                Some(name) => name,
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
        return Err(crate::reference_types::Failure(
            2,
            "Bad input: The given bam input has no sample names.".into(),
        ));
    }
    let value = names.join("\n");
    if !output.starts_with("file:") && fs::write(output, &value).is_ok() {
        return Ok(());
    }
    crate::read_runtime::with_jvm(|env| {
        use crate::reference_types::{hts_path, nio, text, Failure};
        let h = hts_path(env, output)?;
        let path = nio(env, &h)?;
        if output.starts_with("file:")
            && crate::optional_text_output::print(env, Some(output), &value).is_ok()
        {
            return Ok(());
        }
        let uri = env
            .call_method(&path, "toUri", "()Ljava/net/URI;", &[])?
            .l()?;
        Err(Failure(
            3,
            format!(
                "java.lang.RuntimeException: Could not open output stream for {output} (as URI {})",
                text(env, &uri, "toString")?
            ),
        ))
    })
}
