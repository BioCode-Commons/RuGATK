//! SAM-prefixed, dictionary-ordered copy-number annotations.
#![allow(non_snake_case)]

use crate::{
    annotated_interval::AnnotatedInterval,
    annotation_key::{AnnotationKey, AnnotationValueType},
    annotation_map::{AnnotationMap, AnnotationValue},
    copy_number_annotations::ANNOTATIONS,
    copy_number_argument_validation_utils::{illegalArgument, validateIntervals},
    copy_number_formats_utils::{formatDouble, readColumnsFromHeader},
    copy_number_metadata::Metadata,
    failure::HtsResult,
    locatable_metadata::LocatableMetadata,
    simple_interval::SimpleInterval,
    simple_locatable_metadata::SimpleLocatableMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{
    util::{BufferedLineReader, IOUtil},
    SAMTextHeaderCodec,
};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

const STANDARD_COLUMNS: [&str; 3] = ["CONTIG", "START", "END"];

#[derive(Clone, Debug)]
pub struct AnnotatedIntervalCollection {
    metadata: SimpleLocatableMetadata,
    records: Vec<AnnotatedInterval>,
    annotationKeys: Vec<AnnotationKey>,
}

impl PartialEq for AnnotatedIntervalCollection {
    fn eq(&self, that: &Self) -> bool {
        self.metadata == that.metadata && self.records == that.records
    }
}

impl AnnotatedIntervalCollection {
    pub fn new(
        metadata: SimpleLocatableMetadata,
        mut records: Vec<AnnotatedInterval>,
    ) -> HtsResult<Self> {
        let keys = records
            .first()
            .map(|v| v.getAnnotationMap().getKeys())
            .unwrap_or_default();
        let dict = metadata.getSequenceDictionary();
        records.sort_by_key(|v| {
            (
                dict.getSequenceIndex(v.getContig()),
                v.getStart(),
                v.getEnd(),
            )
        });
        Self::validated(metadata, records, keys)
    }

    fn validated(
        metadata: SimpleLocatableMetadata,
        records: Vec<AnnotatedInterval>,
        annotationKeys: Vec<AnnotationKey>,
    ) -> HtsResult<Self> {
        let contigs = metadata
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .filter_map(|r| {
                Some((
                    r.getSequenceName()?.to_owned(),
                    (r.getSequenceIndex(), r.getSequenceLength()),
                ))
            })
            .collect();
        validateIntervals(&records, &contigs, false)?;
        Ok(Self {
            metadata,
            records,
            annotationKeys,
        })
    }

    pub fn getMetadata(&self) -> &SimpleLocatableMetadata {
        &self.metadata
    }
    pub fn getRecords(&self) -> &[AnnotatedInterval] {
        &self.records
    }

    pub fn getColumns(&self) -> Vec<&'static str> {
        STANDARD_COLUMNS
            .into_iter()
            .chain(self.annotationKeys.iter().map(AnnotationKey::getName))
            .collect()
    }

    fn getAnnotationKeys(columns: &[String]) -> HtsResult<Vec<AnnotationKey>> {
        if columns.is_empty() {
            return Err(illegalArgument("TableColumnCollection cannot be empty."));
        }
        if !STANDARD_COLUMNS
            .iter()
            .all(|name| columns.iter().any(|s| s == name))
        {
            return Err(illegalArgument(
                "TableColumnCollection must contain standard columns: [CONTIG, START, END].",
            ));
        }
        Ok(ANNOTATIONS
            .into_iter()
            .filter(|k| columns.iter().any(|name| name == k.getName()))
            .collect())
    }

    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        let columns = readColumnsFromHeader(inputFile)?;
        let annotationKeys = Self::getAnnotationKeys(&columns)?;
        let mut reader =
            BufferedLineReader::new(IOUtil::openFileForReading(inputFile).map_err(user)?);
        let header = SAMTextHeaderCodec::new()
            .decode(&mut reader, inputFile.to_str())
            .map_err(user)?;
        let metadata = SimpleLocatableMetadata::new(header.getSequenceDictionary().clone());
        let mut records = Vec::new();
        let mut seenColumns = false;
        while let Some(line) = reader.readLine().map_err(user)? {
            if line.is_empty() || line.starts_with('@') {
                continue;
            }
            if !seenColumns {
                seenColumns = true;
                continue;
            }
            let row: Vec<_> = line.split('\t').collect();
            if row.len() != columns.len() {
                return Err(user(format!(
                    "Bad input: expected {} columns, found {}.",
                    columns.len(),
                    row.len()
                )));
            }
            records.push(Self::getAnnotatedIntervalRecordFromDataLineDecoder(
                &columns,
                &annotationKeys,
                &row,
            )?);
        }
        // Input collections must already be in strict dictionary order.
        Self::validated(metadata, records, annotationKeys)
    }

    fn getAnnotatedIntervalRecordFromDataLineDecoder(
        columns: &[String],
        annotationKeys: &[AnnotationKey],
        row: &[&str],
    ) -> HtsResult<AnnotatedInterval> {
        let get = |name: &str| {
            row[columns
                .iter()
                .position(|s| s == name)
                .expect("validated column")]
        };
        let number = |text: &str| {
            parseInt(&JStr::from(text))
                .map_err(|_| user(format!("Bad input: invalid integer {text}")))
        };
        let interval = SimpleInterval::new(
            Some(get("CONTIG")),
            number(get("START"))?,
            number(get("END"))?,
        )
        .map_err(user)?;
        let mut annotations = Vec::with_capacity(annotationKeys.len());
        for key in annotationKeys {
            let text = get(key.getName());
            let value = match key.getType() {
                AnnotationValueType::Integer => AnnotationValue::Integer(number(text)?),
                AnnotationValueType::Long => AnnotationValue::Long(text.parse().map_err(user)?),
                AnnotationValueType::Double => AnnotationValue::Double(
                    parseDouble(&JStr::from(text))
                        .map_err(|_| user(format!("Bad input: invalid double {text}")))?,
                ),
                AnnotationValueType::String => AnnotationValue::String(text.to_owned()),
            };
            annotations.push((*key, value));
        }
        Ok(AnnotatedInterval::new(
            interval,
            AnnotationMap::new(annotations)?,
        ))
    }

    fn encode(record: &AnnotatedInterval, writer: &mut impl Write) -> io::Result<()> {
        write!(
            writer,
            "{}\t{}\t{}",
            record.getContig(),
            record.getStart(),
            record.getEnd()
        )?;
        for (_, value) in record.getAnnotationMap().entries() {
            match value {
                AnnotationValue::Double(x) => write!(writer, "\t{}", formatDouble(*x))?,
                other => write!(writer, "\t{other}")?,
            }
        }
        writeln!(writer)
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        let writeAll = || -> io::Result<()> {
            let mut writer = BufWriter::new(File::create(outputFile)?);
            writer.write_all(self.metadata.toHeader().getSAMString().as_bytes())?;
            writeln!(writer, "{}", self.getColumns().join("\t"))?;
            for record in &self.records {
                Self::encode(record, &mut writer)?;
            }
            writer.flush()
        };
        writeAll().map_err(|e| {
            let absolute = if outputFile.is_absolute() {
                outputFile.to_owned()
            } else {
                std::env::current_dir().unwrap_or_default().join(outputFile)
            };
            let message = e.to_string();
            let reason = message.split(" (os error ").next().unwrap_or(&message);
            user(format!(
                "Couldn't write file {} because exception {} ({reason})",
                absolute.display(),
                outputFile.display()
            ))
        })
    }
}
