//! GenomicsDB 1.5.5 vcf2binary.cc. Convert a single callset's locus,
//! REF, ALT and ID into GenomicsDB field bytes without formatting a VCF line.
use std::io::{self, ErrorKind};

pub struct VCF2Binary {
    contig_offset: i64,
    treat_deletions_as_intervals: bool,
}

pub struct Locus<'a> {
    pub row: i64,
    pub column: i64,
    pub end: i64,
    pub reference: &'a [u8],
    pub alternate: &'a [u8],
    pub id: &'a [u8],
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

// For a shorter, literal ALT, HTSlib recognizes a simple deletion when
// ALT ends inside REF after case-insensitive common-prefix trimming.
// Overlapping '*' and symbolic alleles are distinct variant types.
fn deletion(reference: &[u8], alt: &[u8]) -> bool {
    alt.len() < reference.len()
        && (alt == b"*"
            || (!alt.starts_with(b"<") && reference[..alt.len()].eq_ignore_ascii_case(alt)))
}

impl VCF2Binary {
    pub fn new(contig_offset: i64, treat_deletions_as_intervals: bool) -> io::Result<Self> {
        if contig_offset < 0 {
            return Err(invalid("Negative contig offset"));
        }
        Ok(Self {
            contig_offset,
            treat_deletions_as_intervals,
        })
    }

    fn column(&self, position: i32) -> io::Result<i64> {
        if position <= 0 {
            return Err(invalid("Expected positive VCF position"));
        }
        self.contig_offset
            .checked_add(i64::from(position) - 1)
            .ok_or_else(|| invalid("Column overflow"))
    }

    /// POS and INFO/END use one-based inclusive VCF coordinates. A missing
    /// INFO/END is different from the inferred end stored in a VariantContext.
    /// An unmapped callset has a negative row and contributes no cell.
    /// Only the joined ALT field needs caller-owned scratch space.
    pub fn convert_vcf_to_binary_for_callset<'a>(
        &self,
        row: i64,
        position: i32,
        info_end: Option<i32>,
        reference: &'a [u8],
        alternates: impl IntoIterator<Item = &'a [u8]>,
        id: &'a [u8],
        scratch: &'a mut Vec<u8>,
    ) -> io::Result<Option<Locus<'a>>> {
        if row < 0 {
            return Ok(None);
        }
        if reference.is_empty() {
            return Err(invalid("Invalid REF allele"));
        }
        let column = self.column(position)?;
        let mut end = if let Some(v) = info_end {
            self.column(v)?
        } else {
            column
        };
        scratch.clear();
        for alt in alternates {
            if alt.is_empty() {
                return Err(invalid("Empty ALT allele"));
            }
            if info_end.is_none()
                && self.treat_deletions_as_intervals
                && end == column
                && deletion(reference, alt)
            {
                end = column
                    .checked_add((reference.len() - 1) as i64)
                    .ok_or_else(|| invalid("Deletion end overflow"))?;
            }
            if !scratch.is_empty() {
                scratch.push(b'|');
            }
            if alt.starts_with(b"<NON_REF>") {
                scratch.push(b'&');
            } else {
                scratch.extend_from_slice(alt);
            }
        }
        Ok(Some(Locus {
            row,
            column,
            end,
            reference,
            alternate: scratch,
            id: if id == b"." { b"" } else { id },
        }))
    }
}

#[derive(Default)]
pub struct RecordScratch {
    info: super::info_fields::InfoFields,
    format: super::format_fields::FormatFields,
    alt: Vec<u8>,
}

/// Canonical diploid, unphased 0/0 blocks have only seven varying fields.
/// A small inline value survives both emissions without allocating a record.
pub(crate) struct ReferenceBlock {
    pub reference: u8,
    pub dp: [u8; 4],
    pub gq: [u8; 4],
    pub min_dp: [u8; 4],
    pub pl: [[u8; 4]; 3],
}

fn decimal(bytes: &[u8]) -> Option<i32> {
    if bytes.is_empty() || bytes.len() > 9 {
        return None;
    }
    let mut value = 0;
    for &b in bytes {
        let digit = b.wrapping_sub(b'0');
        if digit > 9 {
            return None;
        }
        value = value * 10 + i32::from(digit);
    }
    Some(value)
}

impl ReferenceBlock {
    fn parse(reference: u8, sample: &[u8]) -> Option<Self> {
        let mut fields = sample.strip_prefix(b"0/0:")?.split(|&c| c == b':');
        let dp = decimal(fields.next()?)?.to_le_bytes();
        let gq = decimal(fields.next()?)?.to_le_bytes();
        let min_dp = decimal(fields.next()?)?.to_le_bytes();
        let mut likelihoods = fields.next()?.split(|&c| c == b',');
        let mut pl = [[0; 4]; 3];
        for slot in &mut pl {
            *slot = decimal(likelihoods.next()?)?.to_le_bytes();
        }
        if likelihoods.next().is_some() || fields.next().is_some() {
            return None;
        }
        Some(Self {
            reference,
            dp,
            gq,
            min_dp,
            pl,
        })
    }
}

#[derive(Default)]
pub struct EncodedCell(pub(crate) CellData);

#[derive(Default)]
pub(crate) enum CellData {
    #[default]
    Empty,
    Block(ReferenceBlock),
    General(Box<Fields>),
}

/// END changes between the forward and reverse cells.
#[derive(Default)]
pub(crate) struct Fields {
    bytes: Vec<u8>,
    ends: [u32; 25],
}

impl Fields {
    pub(crate) fn fields(&self) -> impl Iterator<Item = &[u8]> {
        self.ends
            .windows(2)
            .map(|w| &self.bytes[w[0] as usize..w[1] as usize])
    }
}

impl VCF2Binary {
    /// Convert one canonical VCFEncoder record (no newline), with the
    /// contig and callset resolved by the caller. Reject extra samples.
    pub fn convert_record_to_binary(
        &self,
        row: i64,
        contig: &[u8],
        line: &[u8],
        filter_ids: &[(&str, i32)],
        scratch: &mut RecordScratch,
        cell: &mut EncodedCell,
    ) -> io::Result<(i64, i64)> {
        let mut it = line.split(|&c| c == b'\t');
        let mut cols = [&[][..]; 10];
        for dst in &mut cols {
            *dst = it
                .next()
                .filter(|v| !v.is_empty())
                .ok_or_else(|| invalid("Missing gVCF column"))?;
        }
        let [chrom, pos, id, reference, alts, qual, filter, info, format, sample] = cols;
        if it.next().is_some() || chrom != contig || row < 0 {
            return Err(invalid("Unexpected gVCF callset or contig"));
        }
        let position = decimal(pos)
            .or_else(|| std::str::from_utf8(pos).ok()?.parse::<i32>().ok())
            .ok_or_else(|| invalid("Invalid gVCF position"))?;
        if id == b"."
            && reference.len() == 1
            && alts == b"<NON_REF>"
            && qual == b"."
            && filter == b"."
            && format == b"GT:DP:GQ:MIN_DP:PL"
        {
            if let Some(end) = info.strip_prefix(b"END=").and_then(decimal) {
                if let Some(block) = ReferenceBlock::parse(reference[0], sample) {
                    let column = self.column(position)?;
                    let stop = self.column(end)?;
                    if stop < column {
                        return Err(invalid("END precedes POS"));
                    }
                    cell.0 = CellData::Block(block);
                    return Ok((column, stop));
                }
            }
        }
        let alleles = alts.split(|&c| c == b',');
        let count = alleles.clone().count();
        if alleles.clone().any(|a| a == b".") {
            return Err(invalid("Missing gVCF ALT"));
        }
        let end = scratch.info.parse(qual, filter, info, count, filter_ids)?;
        scratch.format.parse(format, sample, count + 1)?;
        let loc = self
            .convert_vcf_to_binary_for_callset(
                row,
                position,
                end,
                reference,
                alleles,
                id,
                &mut scratch.alt,
            )?
            .ok_or_else(|| invalid("Unmapped gVCF row"))?;
        if loc.end < loc.column {
            return Err(invalid("END precedes POS"));
        }
        if !matches!(cell.0, CellData::General(_)) {
            cell.0 = CellData::General(Box::default());
        }
        let CellData::General(cell) = &mut cell.0 else {
            unreachable!()
        };
        cell.bytes.clear();
        cell.bytes.reserve(128);
        let fields = [loc.reference, loc.alternate, loc.id]
            .into_iter()
            .chain(scratch.info.fields())
            .chain(scratch.format.fields());
        for (dst, value) in cell.ends[1..].iter_mut().zip(fields) {
            cell.bytes.extend_from_slice(value);
            *dst = u32::try_from(cell.bytes.len()).map_err(|_| invalid("Oversized cell"))?;
        }
        Ok((loc.column, loc.end))
    }
}
