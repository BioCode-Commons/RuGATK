//! GATK 4.7.0.0 ReadQueryNameComparator.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordComparator, SAMRecordQueryNameComparator, SAMTagValue,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};

pub struct ReadQueryNameComparator;

impl ReadQueryNameComparator {
    /// Lexicographic comparison only. A transfer can match several target
    /// alignments to a single record, without breaking ties by mate or flags.
    pub fn compareReadNames(&self, first: &SAMRecord, second: &SAMRecord) -> HtsResult<i32> {
        SAMRecordQueryNameComparator::new()
            .fileOrderCompare(first, second)
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))
    }

    pub fn compare(&self, a: &SAMRecord, b: &SAMRecord) -> HtsResult<i32> {
        let names = self.compareReadNames(a, b)?;
        if names != 0 {
            return Ok(names);
        }
        match (a.getReadPairedFlag(), b.getReadPairedFlag()) {
            (true, false) => return Ok(-1),
            (false, true) => return Ok(1),
            (true, true) => {
                let attr = |e: ruhtsjdk::htsjdk::samtools::SAMRecordError| {
                    Failure(3, format!("{}: {e}", e.className()))
                };
                if a.getFirstOfPairFlag().map_err(attr)? && b.getSecondOfPairFlag().map_err(attr)? {
                    return Ok(-1);
                }
                if a.getSecondOfPairFlag().map_err(attr)? && b.getFirstOfPairFlag().map_err(attr)? {
                    return Ok(1);
                }
            }
            _ => (),
        }
        let order = a
            .getReadNegativeStrandFlag()
            .cmp(&b.getReadNegativeStrandFlag())
            .then(a.isSecondaryAlignment().cmp(&b.isSecondaryAlignment()))
            .then(
                a.getSupplementaryAlignmentFlag()
                    .cmp(&b.getSupplementaryAlignmentFlag()),
            );
        if !order.is_eq() {
            return Ok(order as i32);
        }
        Ok(hitIndex(a)?.cmp(&hitIndex(b)?) as i32)
    }
}

// SAMRecordToGATKReadAdapter.getAttributeAsInteger also accepts numeric text.
fn hitIndex(read: &SAMRecord) -> HtsResult<Option<i32>> {
    let Some(value) = read
        .getAttribute("HI")
        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?
    else {
        return Ok(None);
    };
    let index = match value {
        SAMTagValue::String(s) => integer::parseInt(&JStr::from(s.as_str())).ok(),
        SAMTagValue::Character(c) => integer::parseInt(&JStr::from_slice(&[*c])).ok(),
        number => number.asInteger().and_then(|i| i32::try_from(i).ok()),
    };
    index.map(Some).ok_or_else(|| Failure(3, format!(
        "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: Attribute HI not of (or convertible to) type integer\nRust source: {}:{}", file!(), line!())))
}
