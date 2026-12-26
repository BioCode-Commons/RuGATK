#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::{Failure, HtsResult},
    region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_header::AnnotatedIntervalHeader,
    region_annotated_interval_writer::AnnotatedIntervalWriter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::j_str::JStr;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

pub struct SimpleAnnotatedIntervalWriter {
    outputFile: PathBuf,
    writer: Option<BufWriter<File>>,
    annotations: Vec<JStr>,
}

impl SimpleAnnotatedIntervalWriter {
    pub fn new(path: &Path) -> HtsResult<Self> {
        let outputFile = std::env::current_dir().map_err(user)?.join(path);
        IOUtil::assertFileIsWritable(&outputFile)
            .map_err(|e| Failure(3, format!("htsjdk.samtools.SAMException: {e}")))?;
        Ok(Self {
            outputFile,
            writer: None,
            annotations: Vec::new(),
        })
    }
}

fn writeField(w: &mut impl Write, field: &str) -> std::io::Result<()> {
    if field.contains(['\t', '\n', '\r', '"', '\\']) {
        w.write_all(b"\"")?;
        for b in field.bytes() {
            if b == b'"' || b == b'\\' {
                w.write_all(b"\\")?;
            }
            w.write_all(&[b])?;
        }
        w.write_all(b"\"")
    } else {
        w.write_all(field.as_bytes())
    }
}

impl AnnotatedIntervalWriter for SimpleAnnotatedIntervalWriter {
    fn writeHeader(&mut self, header: &AnnotatedIntervalHeader) -> HtsResult<()> {
        if self.writer.is_some() {
            return Ok(());
        }
        let mut writer = BufWriter::new(File::create(&self.outputFile).map_err(|_| {
            Failure(
                3,
                format!(
                    "org.broadinstitute.hellbender.exceptions.GATKException: Could not create: {}",
                    self.outputFile.display()
                ),
            )
        })?);
        self.annotations = header.getAnnotations().to_vec();
        let columns: Vec<_> = [
            header.getContigColumnName(),
            header.getStartColumnName(),
            header.getEndColumnName(),
        ]
        .iter()
        .map(|s| s.to_string())
        .chain(self.annotations.iter().map(ToString::to_string))
        .collect();
        for (i, name) in columns.iter().enumerate() {
            if columns[..i].contains(name) {
                return Err(illegalArgument(format!(
                    "more than one column have the same name: {name}"
                )));
            }
        }
        if columns[0].starts_with('#') {
            return Err(illegalArgument(
                "the first column name cannot start with the comment prefix",
            ));
        }
        if let Some(sam) = header.getSamFileHeader() {
            writer
                .write_all(sam.getSAMString().as_bytes())
                .map_err(user)?;
        }
        for (i, name) in columns.iter().enumerate() {
            if i != 0 {
                writer.write_all(b"\t").map_err(user)?;
            }
            writeField(&mut writer, name).map_err(user)?;
        }
        writer.write_all(b"\n").map_err(user)?;
        self.writer = Some(writer);
        Ok(())
    }

    fn add(&mut self, interval: &AnnotatedInterval) -> HtsResult<()> {
        let writer = self
            .writer
            .as_mut()
            .ok_or_else(|| illegalArgument("The header must be written before any intervals."))?;
        writeField(writer, interval.getContig()).map_err(user)?;
        write!(writer, "\t{}\t{}", interval.getStart(), interval.getEnd()).map_err(user)?;
        for key in &self.annotations {
            writer.write_all(b"\t").map_err(user)?;
            let value = interval
                .getAnnotationValue(key)
                .ok_or_else(|| illegalArgument(format!("Missing annotation {key}.")))?;
            writeField(writer, value).map_err(user)?;
        }
        writer.write_all(b"\n").map_err(user)
    }

    fn close(&mut self) -> HtsResult<()> {
        if let Some(mut writer) = self.writer.take() {
            writer.flush().map_err(user)?;
        }
        Ok(())
    }
}
