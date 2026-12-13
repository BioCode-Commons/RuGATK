//! Port of org.broadinstitute.hellbender.tools.walkers.CountVariants.
use crate::io_utils::write_outputs;
use crate::variant_walker::{open_input, Options, Record};
use std::{
    io::{BufRead, Write},
    path::{Path, PathBuf},
};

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
        let input = opts.input.unwrap();
        let sources = [
            PathBuf::from(&input),
            format!("{input}.idx").into(),
            format!("{input}.tbi").into(),
        ];
        write_outputs(&[Path::new(&path)], &sources, |out| {
            write!(out[0], "{count}").map_err(|e| e.to_string())
        })?;
    }
    println!("Tool returned:\n{count}");
    Ok(())
}
