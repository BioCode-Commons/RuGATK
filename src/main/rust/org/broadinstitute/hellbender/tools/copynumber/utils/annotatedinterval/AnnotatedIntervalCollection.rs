#![allow(non_snake_case)]
use crate::{
    annotated_interval_codec_native as codec,
    failure::{Failure, HtsResult},
    region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_writer::AnnotatedIntervalWriter,
    simple_annotated_interval_writer::SimpleAnnotatedIntervalWriter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::IOUtil, SAMFileHeader},
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{
    io::{BufRead, BufReader},
    path::Path,
};

pub struct AnnotatedIntervalCollection {
    samFileHeader: SAMFileHeader,
    annotations: Vec<JStr>,
    records: Vec<AnnotatedInterval>,
}

impl AnnotatedIntervalCollection {
    pub fn create(
        regions: Vec<AnnotatedInterval>,
        header: SAMFileHeader,
        mut annotations: Vec<JStr>,
    ) -> HtsResult<Self> {
        let first = regions.first().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            )
        })?;
        if regions
            .iter()
            .any(|r| !r.getAnnotations().keys().eq(first.getAnnotations().keys()))
        {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Tried to create an AnnotatedIntervalCollection with inconsistent region annotations.".into()));
        }
        annotations.sort();
        let records = regions
            .into_iter()
            .map(|r| Self::copyAnnotatedInterval(r, &annotations))
            .collect();
        Ok(Self {
            samFileHeader: header,
            annotations,
            records,
        })
    }

    pub fn fromPath(input: &Path, headersOfInterest: Option<&[JStr]>) -> HtsResult<Self> {
        let path = HtsPath::new(input.to_str().ok_or("Invalid UTF-8 path")?).map_err(user)?;
        let uri = path.getURIString();
        if !input.exists() {
            return Err(user(format!(
                "Couldn't read file {uri}. Error was: It doesn't exist."
            )));
        }
        if !codec::canDecode(uri) {
            return Err(user(format!("Bad input: Could not parse xsv file: {uri}")));
        }
        let mut lines = BufReader::new(IOUtil::openFileForReading(input).map_err(user)?).lines();
        let (mut decoder, header) = codec::readActualHeader(&mut lines)?;
        let mut annotations: Vec<_> = header
            .getAnnotations()
            .iter()
            .filter(|h| headersOfInterest.is_none_or(|keep| keep.contains(h)))
            .cloned()
            .collect();
        annotations.sort();
        let mut records = Vec::new();
        for line in lines {
            if let Some(record) = codec::decode(&mut decoder, &header, &line.map_err(user)?)? {
                records.push(Self::copyAnnotatedInterval(record, &annotations));
            }
        }
        let samFileHeader = header.intoSamFileHeader().unwrap_or_default();
        Ok(Self {
            samFileHeader,
            annotations,
            records,
        })
    }

    fn copyAnnotatedInterval(record: AnnotatedInterval, selected: &[JStr]) -> AnnotatedInterval {
        if record.getAnnotations().keys().eq(selected) {
            return record;
        }
        let columns = record
            .getAnnotations()
            .iter()
            .filter(|(name, _)| selected.binary_search(name).is_ok())
            .map(|(name, value)| (name.clone(), value.clone()))
            .collect();
        AnnotatedInterval::new(record.getInterval().clone(), columns)
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        let mut writer = SimpleAnnotatedIntervalWriter::new(outputFile)?;
        writer.writeHeader(&codec::createHeaderForWriter(
            &self.annotations,
            &self.samFileHeader,
        )?)?;
        for record in &self.records {
            writer.add(record)?;
        }
        writer.close()
    }

    pub fn getSamFileHeader(&self) -> &SAMFileHeader {
        &self.samFileHeader
    }
    pub fn getComments(&self) -> &[String] {
        self.samFileHeader.getComments()
    }
    pub fn getAnnotations(&self) -> &[JStr] {
        &self.annotations
    }
    pub fn getRecords(&self) -> &[AnnotatedInterval] {
        &self.records
    }
    pub fn size(&self) -> usize {
        self.records.len()
    }
    pub(crate) fn intoParts(self) -> (SAMFileHeader, Vec<JStr>, Vec<AnnotatedInterval>) {
        (self.samFileHeader, self.annotations, self.records)
    }
}
