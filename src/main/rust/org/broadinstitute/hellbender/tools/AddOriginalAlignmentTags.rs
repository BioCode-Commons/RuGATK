//! AddOriginalAlignmentTags.java. Preserve the original alignment and mate contig.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_read_writer::GATKReadWriter,
    queryname_sam::{exception, sam_error, unsupported},
    read_walker_native::{mapped, sam::SAMWriterReadWalker},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};
use rupicard_jdk::java::lang::double;

pub(crate) const MATE_CONTIG_TAG_NAME: &str = "XM";
pub(crate) const OA_TAG_NAME: &str = "OA";

/// First component of an already fetched OA tag. A comma is a single
/// unit in both UTF-8 and UTF-16, so neither form requires transcoding.
#[inline]
pub(crate) fn getOAContig<Unit: Copy + Eq + From<u8>>(oa: &[Unit]) -> Result<&[Unit], &'static str> {
    let separator = Unit::from(b',');
    let Some(end) = oa.iter().position(|&unit| unit == separator) else {
        return Ok(oa);
    };
    // String.split(",") drops every trailing empty field. All separators
    // leave no first field, while an empty input has no matches at all.
    if end == 0 && oa.iter().all(|&unit| unit == separator) {
        return Err("java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0");
    }
    Ok(&oa[..end])
}

// Decimal rendering for the integer fields in OA. Write directly into the
// reused string, including negative NM values and the full signed i32 range.
fn appendInteger(value: &mut String, number: i32) {
    if number < 0 {
        value.push('-');
    }
    let mut n = number.unsigned_abs();
    if n < 10 {
        value.push(char::from(b'0' + n as u8));
        return;
    }
    let mut digits = [0u8; 10];
    let mut first = digits.len();
    while n != 0 {
        first -= 1;
        digits[first] = b'0' + (n % 10) as u8;
        n /= 10;
    }
    value.push_str(std::str::from_utf8(&digits[first..]).expect("decimal digits"));
}

fn addOATag(read: &SAMRecord, value: &mut String) -> HtsResult<()> {
    value.clear();
    if mapped(read) {
        let contig = read.getReferenceName();
        if contig.contains(',') {
            value.push_str(&contig.replace(',', "_"));
        } else {
            value.push_str(contig);
        }
        let start = read.getAlignmentStart();
        let strand = if read.getReadNegativeStrandFlag() {
            ",-,"
        } else {
            ",+,"
        };
        let cigar = read.getCigar().map_err(sam_error)?;
        let quality = read.getMappingQuality();
        // TextCigarCodec.encode, appended directly to the reusable OA field.
        value.push(',');
        appendInteger(value, start);
        value.push_str(strand);
        if cigar.isEmpty() {
            value.push('*');
        } else {
            for element in cigar {
                appendInteger(value, element.getLength());
                value.push(char::from(element.getOperator().enumToCharacter()));
            }
        }
        value.push(',');
        appendInteger(value, quality);
        value.push(',');
        if let Some(nm) = read.pending_leading_byte_tag(i16::from_le_bytes(*b"NM")) {
            appendInteger(value, nm);
            value.push(';');
            return Ok(());
        }
        // Java String.format("%s", null) writes the literal "null".
        let nm = match read
            .getAttribute("NM")
            .map_err(|e| exception(e.className(), e))?
        {
            None => "null".to_owned(),
            Some(SAMTagValue::String(s)) => s.clone(),
            Some(SAMTagValue::Float(f)) => double::floatToString(*f),
            Some(SAMTagValue::Character(c)) => String::from_utf16_lossy(&[*c]),
            Some(SAMTagValue::ByteArray(b)) => {
                String::from_utf8(b.toVec()).map_err(|_| unsupported("non-UTF-8 NM tag"))?
            }
            Some(n) => n
                .asInteger()
                .ok_or_else(|| unsupported("non-byte array NM tag"))?
                .to_string(),
        };
        value.push_str(&nm);
        value.push(';');
    } else {
        value.push_str("*,0,*,*,0,0;");
    }
    Ok(())
}

fn addMateContigTag(read: &SAMRecord, mate: &mut String) -> HtsResult<()> {
    if !read.getReadPairedFlag() {
        return Err(exception(
            "java.lang.IllegalStateException",
            "Cannot get mate information for an unpaired read",
        ));
    }
    mate.clear();
    mate.push_str(
        if read.getMateUnmappedFlag().map_err(sam_error)? || read.getMateAlignmentStart() == 0 {
            "*"
        } else {
            read.getMateReferenceName()
        },
    );
    Ok(())
}

#[derive(Default)]
pub(crate) struct AddOriginalAlignmentTags {
    oa: String,
    mate: String,
    encoded: Vec<u8>,
}
impl SAMWriterReadWalker for AddOriginalAlignmentTags {
    const TOOL: &'static str = "AddOriginalAlignmentTags";
    fn new(
        _: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        Ok(Self::default())
    }

    fn apply(
        &mut self,
        writer: &mut impl GATKReadWriter,
        mut read: SAMRecord,
    ) -> HtsResult<()> {
        addOATag(&read, &mut self.oa)?;
        // The Java OA setter precedes the exception on unpaired reads.
        // Only stage both edits together when mate access cannot fail.
        if read.getReadPairedFlag() {
            addMateContigTag(&read, &mut self.mate)?;
            let edits = [
                (i16::from_le_bytes(*b"OA"), self.oa.as_str()),
                (i16::from_le_bytes(*b"XM"), self.mate.as_str()),
            ];
            if read.try_insert_unordered_bam_strings(&edits, &mut self.encoded) {
                return writer.addRead(read);
            }
        }
        read.setAttribute(
            OA_TAG_NAME,
            SAMTagValue::String(std::mem::take(&mut self.oa)),
        )
        .map_err(|e| exception(e.className(), e))?;
        if !read.getReadPairedFlag() {
            addMateContigTag(&read, &mut self.mate)?;
        }
        read.setAttribute(
            MATE_CONTIG_TAG_NAME,
            SAMTagValue::String(std::mem::take(&mut self.mate)),
        )
        .map_err(|e| exception(e.className(), e))?;
        writer.addRead(read)
    }
}
