//! MoleculeID.java. The numeric prefix groups fragments from both strands.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::exception,
    read_utils_native::getQualityTagAsString,
    reads_with_same_umi::FGBIO_MI_TAG_DELIMITER,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::borrow::Cow;

pub(crate) struct MoleculeID {
    moleculeNumber: i32,
    strand: Cow<'static, str>,
}

impl MoleculeID {
    pub(crate) fn new(read: &SAMRecord) -> HtsResult<Self> {
        let tag = Self::tag(read)?;
        let (number, strand) = Self::splitTag(&tag)?;
        Self::fromSplit(number, strand)
    }

    pub(crate) fn fromParts(moleculeNumber: i32, strand: &str) -> Self {
        let strand = match strand {
            "A" => Cow::Borrowed("A"),
            "B" => Cow::Borrowed("B"),
            other => Cow::Owned(other.to_owned()),
        };
        Self { moleculeNumber, strand }
    }

    pub(crate) fn getMoleculeNumber(&self) -> i32 {
        self.moleculeNumber
    }

    pub(crate) fn getStrand(&self) -> &str {
        &self.strand
    }

    pub(crate) fn getSAMField(&self) -> String {
        format!("{}{}{}", self.moleculeNumber, FGBIO_MI_TAG_DELIMITER, self.getStrand())
    }

    pub(crate) fn tag(read: &SAMRecord) -> HtsResult<Cow<'_, str>> {
        // GATKRead.getAttributeAsString also accepts numeric and byte-array attributes.
        getQualityTagAsString(read, "MI")?.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "String.split(String)" because "MITag" is null"#,
        ))
    }

    pub(crate) fn getMoleculeNumberOfRead(read: &SAMRecord) -> HtsResult<i32> {
        Self::splitTag(&Self::tag(read)?).map(|(number, _)| number)
    }

    // Split the actual SAM text once. The second field is deliberately
    // optional until the walker knows which family the read belongs to.
    pub(crate) fn splitTag(tag: &str) -> HtsResult<(i32, Option<&str>)> {
        let trimmed = tag.trim_end_matches(FGBIO_MI_TAG_DELIMITER);
        if !tag.is_empty() && trimmed.is_empty() {
            return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0"));
        }
        let mut fields = trimmed.split(FGBIO_MI_TAG_DELIMITER);
        let field = fields.next().unwrap_or_default();
        Ok((Self::parseMoleculeNumber(field)?, fields.next()))
    }

    fn parseMoleculeNumber(field: &str) -> HtsResult<i32> {
        // Ordinary signed decimal identifiers need no temporary UTF-16 array.
        // Use Integer.parseInt for Java digits outside ASCII and malformed inputs.
        if let Ok(number) = field.parse::<i32>() {
            return Ok(number);
        }
        parseInt(&JStr::from(field)).map_err(|_| {
            exception("java.lang.NumberFormatException", format!(r#"For input string: "{field}""#))
        })
    }

    fn strand(tag: &str) -> HtsResult<&str> {
        let trimmed = tag.trim_end_matches(FGBIO_MI_TAG_DELIMITER);
        trimmed.split(FGBIO_MI_TAG_DELIMITER).nth(1).ok_or_else(|| {
            let length = if !tag.is_empty() && trimmed.is_empty() { 0 } else { 1 };
            exception("java.lang.ArrayIndexOutOfBoundsException",
                format!("Index 1 out of bounds for length {length}"))
        })
    }

    pub(crate) fn fromSplit(number: i32, strand: Option<&str>) -> HtsResult<Self> {
        let strand = strand.ok_or_else(|| exception(
            "java.lang.ArrayIndexOutOfBoundsException", "Index 1 out of bounds for length 1",
        ))?;
        Ok(Self::fromParts(number, strand))
    }

    pub(crate) fn getStrandOfRead(read: &SAMRecord) -> HtsResult<Cow<'_, str>> {
        match Self::tag(read)? {
            Cow::Borrowed(tag) => Ok(Cow::Borrowed(Self::strand(tag)?)),
            Cow::Owned(tag) => Ok(Cow::Owned(Self::strand(&tag)?.to_owned())),
        }
    }

    pub(crate) fn strandCounts(strand: &str) -> (usize, usize) {
        match strand {
            "A" => (1, 0),
            "B" => (0, 1),
            _ => (0, 0),
        }
    }

    pub(crate) fn countStrands(reads: &[SAMRecord]) -> HtsResult<(usize, usize)> {
        let (mut a, mut b) = (0, 0);
        for read in reads {
            let (da, db) = Self::strandCounts(&Self::getStrandOfRead(read)?);
            a += da;
            b += db;
        }
        Ok((a, b))
    }
}
