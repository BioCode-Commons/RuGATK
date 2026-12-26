//! SATagBuilder.java. Preserve existing SA units when splitting the family.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, queryname_sam::{exception, sam_error}};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::fmt::Write;

pub(crate) struct SATagBuilder {
    supplementaryReads: String,
    thisRead: String,
    primary: bool,
}

fn invalid(message: String) -> Failure {
    exception("org.broadinstitute.hellbender.exceptions.GATKException", message)
}

fn validCigar(text: &str) -> bool {
    if text == "*" { return true; }
    let mut digits = false;
    for b in text.bytes() {
        if b.is_ascii_digit() { digits = true; }
        else if digits && b"MIDNSHPX=".contains(&b) { digits = false; }
        else { return false; }
    }
    !digits && !text.is_empty()
}

impl SATagBuilder {
    fn parseSATag(text: &str) -> HtsResult<String> {
        let mut result = String::new();
        for unit in text.trim_end_matches(';').split(';') {
            let fields: Vec<_> = unit.split(',').collect();
            let [name, pos, strand, cigar, mq, nm] = fields.as_slice() else {
                return Err(invalid(format!("Could not parse SATag: {unit}")));
            };
            let numeric = |v: &str| -> HtsResult<bool> {
                if v == "*" { return Ok(true); }
                parseInt(&JStr::from(v)).map(|n| n >= 0).map_err(|_| {
                    exception("java.lang.NumberFormatException", format!("For input string: \"{v}\""))
                })
            };
            if !numeric(pos)? { return Err(invalid(format!("Could not parse POS in SATag: {unit}"))); }
            if !validCigar(cigar) { return Err(invalid(format!("Could not parse cigar in SATag: {unit}"))); }
            if !numeric(mq)? { return Err(invalid(format!("Could not parse MapQ in SATag: {unit}"))); }
            let strand = if *strand == "-" { "-" } else { "+" };
            write!(result, "{name},{pos},{strand},{cigar},{mq},{nm};").unwrap();
        }
        Ok(result)
    }

    fn new(read: &SAMRecord) -> HtsResult<Self> {
        let supplementaryReads = read.getStringAttribute("SA")
            .map_err(|e| exception(e.className(),e))?.map(Self::parseSATag).transpose()?.unwrap_or_default();
        let strand = if read.getFlags() & 16 == 0 { '+' } else { '-' };
        // SplitNCigarReads removes NM from the split family before building SA.
        let thisRead = format!("{},{},{strand},{},{},*;", read.getReferenceName(),
            read.getAlignmentStart(), read.getCigar().map_err(sam_error)?, read.getMappingQuality());
        Ok(Self { supplementaryReads, thisRead, primary: read.getFlags() & 0x800 == 0 })
    }

    fn addTag(&mut self, other: &Self) {
        if other.primary { self.supplementaryReads.insert_str(0, &other.thisRead); }
        else { self.supplementaryReads.push_str(&other.thisRead); }
    }

    pub(crate) fn setReadsAsSupplemental(reads: &mut [SAMRecord]) -> HtsResult<()> {
        let mut tags = Vec::with_capacity(reads.len());
        for (i,read) in reads.iter_mut().enumerate() {
            if i != 0 { read.setFlags(read.getFlags() | 0x800); }
            tags.push(Self::new(read)?);
        }
        for i in 0..tags.len() {
            let (previous, rest) = tags.split_at_mut(i);
            let (target, following) = rest.split_first_mut().expect("index in bounds");
            for tag in previous.iter().chain(following.iter()) { target.addTag(tag); }
        }
        for (read,tag) in reads.iter_mut().zip(tags) {
            if !tag.supplementaryReads.is_empty() {
                read.setAttribute("SA", SAMTagValue::String(tag.supplementaryReads))
                    .map_err(|e| exception(e.className(),e))?;
            }
        }
        Ok(())
    }
}
