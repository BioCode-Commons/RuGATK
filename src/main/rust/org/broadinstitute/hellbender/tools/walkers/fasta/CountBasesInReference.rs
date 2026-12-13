//! Per-base counts and text output from GATK 4.7.0.0 CountBasesInReference.
use crate::{htsjdk_io, reference_walker};
use std::{ffi::OsStr, fmt::Write};

pub fn run(args: &[String]) -> Result<(), String> {
    let mut reference = None;
    let mut output = None;
    let mut intervals = Vec::new();
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let (flag, inline) = arg
            .split_once('=')
            .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
        let value = inline
            .or_else(|| args.next().map(String::as_str))
            .filter(|v| !v.is_empty())
            .ok_or_else(|| format!("{flag} requires a value"))?;
        let option = flag
            .strip_prefix("--")
            .or_else(|| flag.strip_prefix('-'))
            .unwrap_or("");
        match option {
            "R" | "reference" if reference.is_none() => reference = Some(value),
            "O" | "output" if output.is_none() => output = Some(value),
            "L"
            | "intervals"
            | "XL"
            | "exclude-intervals"
            | "ip"
            | "interval-padding"
            | "ixp"
            | "interval-exclusion-padding"
            | "isr"
            | "interval-set-rule"
            | "imr"
            | "interval-merging-rule" => {
                intervals.push(flag.to_owned());
                intervals.push(value.to_owned());
            }
            _ => return Err(format!("unsupported or duplicate argument {flag}")),
        }
    }

    let reference = reference.ok_or("a reference (-R) is required")?;
    let mut counts = [0_i64; 256];
    reference_walker::visit_bases(reference, &intervals, |bases| {
        for &base in bases {
            // GATK uses a signed Java byte as the array index.
            if base > 127 {
                return Err("reference base exceeds the signed byte index range".into());
            }
            let n = &mut counts[usize::from(base)];
            *n = n.wrapping_add(1);
        }
        Ok(())
    })?;

    let mut text = String::new();
    for (base, count) in counts.iter().enumerate() {
        if *count > 0 {
            writeln!(text, "{} : {count}", char::from(base as u8)).expect("writing to String");
        }
    }
    if let Some(path) = output {
        htsjdk_io::with_stdin(
            "org.biocodecommons.rugatk.io.ReferenceInput",
            &[OsStr::new(path), OsStr::new("write-counts")],
            |input| input.write_all(text.as_bytes()).map_err(|e| e.to_string()),
        )?;
    }
    print!("{text}");
    println!("Tool returned:\n0");
    Ok(())
}
