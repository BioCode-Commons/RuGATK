//! Port of org.broadinstitute.hellbender.tools.walkers.CountVariants.
use crate::variant_walker::{open_input, Options, Record};
use std::{fs, io::BufRead};

pub fn run(args: &[String]) -> Result<(), String> {
    let opts = Options::parse(args, false)?;
    let (reader, header) = open_input(&opts)?;
    let mut count = 0u64;
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let record = Record::parse(&line, &header)?;
        if header.overlaps(&record) {
            count += 1;
        }
    }
    if let Some(path) = opts.output {
        fs::write(&path, count.to_string()).map_err(|e| format!("{path}: {e}"))?;
    }
    println!("Tool returned:\n{count}");
    Ok(())
}
