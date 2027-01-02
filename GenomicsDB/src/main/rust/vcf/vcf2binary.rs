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

// GenomicsDB 1.5.5 uses its pinned HTSlib classification when END is
// missing. For a shorter literal, remove a common prefix, then check that
// the remaining ALT matches the entire suffix of REF. The unshared span
// can be at the left edge, in the middle, or at the right edge.
fn deletion(reference: &[u8], alt: &[u8]) -> bool {
    if alt.len() >= reference.len() || alt.starts_with(b"<") {
        return false;
    }
    if alt == b"*" {
        return true;
    }
    let prefix = reference
        .iter()
        .zip(alt)
        .take_while(|(r, a)| r.eq_ignore_ascii_case(a))
        .count();
    let rest = &alt[prefix..];
    reference[reference.len() - rest.len()..].eq_ignore_ascii_case(rest)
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

// Scan a decimal and consume its separator in one pass. Longer, signed,
// missing or differently separated values stay with the general decoder.
#[inline]
fn decimal_before(bytes: &mut &[u8], separator: u8) -> Option<i32> {
    let mut value = 0;
    for (i, &b) in bytes.iter().take(10).enumerate() {
        if b == separator && i > 0 {
            *bytes = &bytes[i + 1..];
            return Some(value);
        }
        let digit = b.wrapping_sub(b'0');
        if digit > 9 || i == 9 {
            return None;
        }
        value = value * 10 + i32::from(digit);
    }
    None
}

impl ReferenceBlock {
    #[inline]
    fn parse(reference: u8, sample: &[u8]) -> Option<Self> {
        let mut rest = sample.strip_prefix(b"0/0:")?;
        let dp = decimal_before(&mut rest, b':')?.to_le_bytes();
        let gq = decimal_before(&mut rest, b':')?.to_le_bytes();
        let min_dp = decimal_before(&mut rest, b':')?.to_le_bytes();
        let pl = [
            decimal_before(&mut rest, b',')?.to_le_bytes(),
            decimal_before(&mut rest, b',')?.to_le_bytes(),
            decimal(rest)?.to_le_bytes(),
        ];
        Some(Self { reference, dp, gq, min_dp, pl })
    }

    // Match the exact wire representation before splitting every VCF
    // column. Any deviation falls through to the existing checked parser.
    #[inline]
    fn from_line(contig: &[u8], line: &[u8]) -> Option<(i32, i32, Self)> {
        let mut rest = line.strip_prefix(contig)?.strip_prefix(b"\t")?;
        let position = decimal_before(&mut rest, b'\t')?;
        let (&base, tail) = rest.strip_prefix(b".\t")?.split_first()?;
        if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N') {
            return None;
        }
        rest = tail.strip_prefix(b"\t<NON_REF>\t.\t.\tEND=")?;
        let end = decimal_before(&mut rest, b'\t')?;
        let sample = rest.strip_prefix(b"GT:DP:GQ:MIN_DP:PL\t")?;
        Some((position, end, Self::parse(base, sample)?))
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
        if row >= 0 && !contig.is_empty() && !contig.contains(&b'\t') {
            if let Some((start, stop, block)) = ReferenceBlock::from_line(contig, line) {
                let start = self.column(start)?;
                let stop = self.column(stop)?;
                if stop < start {
                    return Err(invalid("END precedes POS"));
                }
                cell.0 = CellData::Block(block);
                return Ok((start, stop));
            }
        }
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

// Reblocked gVCFs include fixed counts and per-allele vectors. Keep the
// original reference block and ordinary cell representations independent
// of this projection. The sort queue stores each extended payload only once.
use super::info_fields::{float, integer};
use crate::genomicsdb::{
    variant_array_schema::FieldType,
    vid_mapper::{AlleleValues, ImportField, ImportLayout},
};

#[derive(Clone, Default)]
pub(crate) struct ProjectedCell {
    data: Vec<u8>,
    ends: Vec<u32>,
    // Boundaries and constant bytes may be reused only for this exact
    // validated template. Dynamic field indices include the leading END.
    pub(crate) block_fields: Option<std::sync::Arc<[usize; 5]>>,
}
impl ProjectedCell {
    pub(crate) fn field(&self, attribute: usize) -> &[u8] {
        &self.data[self.ends[attribute - 1] as usize..self.ends[attribute] as usize]
    }
    pub(crate) fn fields(&self) -> impl ExactSizeIterator<Item = &[u8]> {
        self.ends
            .windows(2)
            .map(|s| &self.data[s[0] as usize..s[1] as usize])
    }
    fn push(&mut self, value: &[u8]) -> io::Result<()> {
        self.data.extend_from_slice(value);
        self.ends
            .push(u32::try_from(self.data.len()).map_err(|_| invalid("Oversized cell"))?);
        Ok(())
    }
}

// A scratch buffer belongs to one projected layout for the life of an
// import batch. Capture its first fully validated canonical row, including
// each schema-specific null representation and field boundary. Subsequent
// rows of that exact shape vary only in the reference byte and four values.
struct BlockTemplate {
    cell: ProjectedCell,
    positions: [usize; 4],
    fields: std::sync::Arc<[usize; 5]>,
}

impl BlockTemplate {
    fn capture(layout: &ImportLayout, cell: &ProjectedCell) -> Option<Self> {
        let mut positions = [0; 4];
        let mut fields = [1; 5];
        for (slot, (field, width)) in [(1, 4), (2, 4), (4, 4), (7, 12)].into_iter().enumerate() {
            let i = 5 + layout.info.len() + layout.format.iter().position(|&n| n == field)?;
            if cell.ends[i + 1] - cell.ends[i] != width {
                return None;
            }
            positions[slot] = cell.ends[i] as usize;
            fields[slot + 1] = i + 1;
        }
        Some(Self { cell: cell.clone(), positions, fields: std::sync::Arc::new(fields) })
    }

    fn encode(&self, dst: &mut ProjectedCell, block: &ReferenceBlock) {
        if !dst.block_fields.as_ref().is_some_and(|f| std::sync::Arc::ptr_eq(f, &self.fields)) {
            dst.data.clone_from(&self.cell.data);
            dst.ends.clone_from(&self.cell.ends);
            dst.block_fields = Some(self.fields.clone());
        }
        dst.data[0] = block.reference;
        let [dp, gq, min_dp, pl] = self.positions;
        dst.data[dp..dp + 4].copy_from_slice(&block.dp);
        dst.data[gq..gq + 4].copy_from_slice(&block.gq);
        dst.data[min_dp..min_dp + 4].copy_from_slice(&block.min_dp);
        dst.data[pl..pl + 12].copy_from_slice(block.pl.as_flattened());
    }
}

#[derive(Default)]
pub(crate) struct ProjectedScratch {
    template: Option<BlockTemplate>,
    alt: Vec<u8>,
    filters: Vec<u8>,
    info: Vec<Vec<u8>>,
    format: super::format_fields::FormatFields,
    offsets: Vec<u64>,
}

// GenomicsDBMultiDVectorField::str_to_element treats empty values and
// NaN as BCF sentinels. A literal '.' inside a matrix is parsed as zero.
fn matrix_integer(bytes: &[u8]) -> [u8; 4] {
    if bytes.is_empty() || bytes.eq_ignore_ascii_case(b"NaN") {
        return i32::MIN.to_le_bytes();
    }
    // The original reads an integer prefix with strtoll(base = 0) and
    // then narrows it to an int, including for zero-prefixed integers.
    let digits = bytes.trim_ascii_start();
    let negative = digits.first() == Some(&b'-');
    let digits = match digits.first() {
        Some(b'-' | b'+') => &digits[1..],
        _ => digits,
    };
    let (radix, digits) = match digits {
        [b'0', b'X' | b'x', rest @ ..] => (16, rest),
        [b'0', ..] => (8, digits),
        _ => (10, digits),
    };
    let mut value = 0_i64;
    for &b in digits {
        let Some(digit) = char::from(b).to_digit(radix) else {
            break;
        };
        let d = i64::from(digit);
        value = value
            .saturating_mul(i64::from(radix))
            .saturating_add(if negative { -d } else { d });
    }
    (value as i32).to_le_bytes()
}

fn matrix_float(bytes: &[u8]) -> io::Result<[u8; 4]> {
    if bytes.is_empty() || bytes.eq_ignore_ascii_case(b"NaN") {
        return Ok(0x7f80_0001u32.to_le_bytes());
    }
    if bytes == b"." {
        return Ok(0_f32.to_le_bytes());
    }
    // strtof rounds directly to single precision, unlike the scalar
    // VCF parser's conversion through a double.
    std::str::from_utf8(bytes.trim_ascii())
        .ok()
        .and_then(|s| s.parse::<f32>().ok())
        .filter(|n| n.is_finite())
        .map(f32::to_le_bytes)
        .ok_or_else(|| invalid("Invalid GenomicsDB matrix float"))
}

// GenomicsDBMultiDVector: data size in bytes, concatenated primitive
// values, number of outer entries and a terminal-inclusive offset table.
fn matrix(
    output: &mut [Vec<u8>],
    bytes: &[u8],
    separators: [u8; 2],
    values: AlleleValues,
    alleles: usize,
    offsets: &mut Vec<u64>,
) -> io::Result<()> {
    offsets.clear();
    offsets.push(0);
    let width = if values == AlleleValues::Histogram {
        2
    } else {
        1
    };
    let members = output
        .get_mut(..width)
        .ok_or_else(|| invalid("Missing matrix column"))?;
    for out in members.iter_mut() {
        out.extend_from_slice(&0u64.to_le_bytes());
    }
    for row in bytes.split(|&v| v == separators[0]) {
        let mut elements = row.split(|&v| v == separators[1]);
        while let Some(element) = elements.next() {
            let word = match values {
                AlleleValues::Integer => matrix_integer(element),
                AlleleValues::Float => matrix_float(element)?,
                AlleleValues::Histogram => {
                    // In a partial final tuple the absent weight is
                    // padded with BCF missing to keep offsets identical.
                    members[1]
                        .extend_from_slice(&matrix_integer(elements.next().unwrap_or_default()));
                    matrix_float(element)?
                }
            };
            members[0].extend_from_slice(&word);
        }
        offsets.push((members[0].len() - 8) as u64);
    }
    if offsets.len() != alleles + 1 {
        return Err(invalid("Incorrect Number=R INFO vector length"));
    }
    for out in members {
        let size = (out.len() - 8) as u64;
        out[..8].copy_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&(alleles as u64).to_le_bytes());
        for &offset in offsets.iter() {
            out.extend_from_slice(&offset.to_le_bytes());
        }
    }
    Ok(())
}

fn parse_column(
    field: &ImportField,
    output: &mut [Vec<u8>],
    value: &[u8],
    alts: usize,
    offsets: &mut Vec<u64>,
) -> io::Result<()> {
    if let Some((separators, values)) = field.matrix {
        return matrix(output, value, separators, values, alts + 1, offsets);
    }
    let out = &mut output[0];
    if field.kind == FieldType::Char && field.length.is_none() {
        if !value.iter().all(u8::is_ascii_graphic) {
            return Err(invalid("Unsupported INFO string character"));
        }
        out.extend_from_slice(value);
        return Ok(());
    }
    for v in value.split(|&b| b == b',') {
        let word = match (field.kind, v) {
            (FieldType::Int32, b".") => i32::MIN.to_le_bytes(),
            (FieldType::Float32, b".") => 0x7f800001u32.to_le_bytes(),
            (FieldType::Int32, _) => integer(v)?.to_le_bytes(),
            (FieldType::Float32, _) => float(v)?,
            _ => return Err(invalid("Unsupported INFO attribute")),
        };
        out.extend_from_slice(&word);
    }
    let length = out.len() / 4;
    if field.length.is_some_and(|n| n != length) || (field.alt_count && length != alts) {
        return Err(invalid("Incorrect INFO field length"));
    }
    Ok(())
}

impl VCF2Binary {
    pub(crate) fn convert_projected_record(
        &self,
        row: i64,
        contig: &[u8],
        line: &[u8],
        layout: &ImportLayout,
        scratch: &mut ProjectedScratch,
        cell: &mut ProjectedCell,
    ) -> io::Result<(i64, i64)> {
        if let Some(template) = &scratch.template {
            if row >= 0 && !contig.is_empty() && !contig.contains(&b'\t') {
                if let Some((start, stop, block)) = ReferenceBlock::from_line(contig, line) {
                    let start = self.column(start)?;
                    let stop = self.column(stop)?;
                    if stop < start {
                        return Err(invalid("END precedes POS"));
                    }
                    template.encode(cell, &block);
                    return Ok((start, stop));
                }
            }
        }
        let mut columns = line.split(|&b| b == b'\t');
        let mut entry = [&[][..]; 10];
        for field in &mut entry {
            *field = columns
                .next()
                .filter(|s| !s.is_empty())
                .ok_or_else(|| invalid("Missing gVCF column"))?;
        }
        let [chrom, pos, id, reference, alts, qual, filter, info, format, sample] = entry;
        if columns.next().is_some() || chrom != contig || row < 0 {
            return Err(invalid("Unexpected gVCF callset or contig"));
        }
        let position = integer(pos)?;
        let mut capture = false;
        if id == b"."
            && reference.len() == 1
            && alts == b"<NON_REF>"
            && qual == b"."
            && filter == b"."
            && format == b"GT:DP:GQ:MIN_DP:PL"
        {
            if let Some(stop) = info.strip_prefix(b"END=").and_then(decimal) {
                if let Some(block) = ReferenceBlock::parse(reference[0], sample) {
                    if let Some(template) = &scratch.template {
                        let column = self.column(position)?;
                        let end = self.column(stop)?;
                        if end < column {
                            return Err(invalid("END precedes POS"));
                        }
                        template.encode(cell, &block);
                        return Ok((column, end));
                    }
                    capture = true;
                }
            }
        }
        let alternates = alts.split(|&b| b == b',');
        let count = alternates.clone().count();
        if alternates.clone().any(|a| a == b".") {
            return Err(invalid("Missing gVCF ALT"));
        }
        let mut end = None;
        scratch.filters.clear();
        if filter != b"." {
            for name in filter.split(|&b| b == b';') {
                let index = layout
                    .filters
                    .get(name)
                    .copied()
                    .or_else(|| (name == b"PASS").then_some(-1))
                    .ok_or_else(|| invalid("Undeclared VCF filter"))?;
                scratch.filters.extend_from_slice(&index.to_le_bytes());
            }
        }
        scratch.info.resize_with(layout.info.len(), Vec::new);
        for dst in &mut scratch.info {
            dst.clear();
        }
        if info != b"." {
            for field in info.split(|&b| b == b';') {
                let Some(at) = field.iter().position(|&b| b == b'=') else {
                    let i = *layout
                        .indices
                        .get(field)
                        .ok_or_else(|| invalid("Undeclared INFO flag"))?;
                    let declaration = &layout.info[i];
                    if declaration.kind != FieldType::Char || declaration.length != Some(1) {
                        return Err(invalid("Expected an INFO field value"));
                    }
                    if !scratch.info[i].is_empty() {
                        return Err(invalid("Duplicate INFO field"));
                    }
                    scratch.info[i].push(1);
                    continue;
                };
                let (name, value) = (&field[..at], &field[at + 1..]);
                if value == b"." {
                    continue;
                }
                if name == b"END" {
                    end = Some(integer(value)?);
                    continue;
                }
                let i = *layout
                    .indices
                    .get(name)
                    .ok_or_else(|| invalid("Undeclared INFO field"))?;
                if !scratch.info[i].is_empty() {
                    return Err(invalid("Duplicate INFO field"));
                }
                parse_column(
                    &layout.info[i],
                    &mut scratch.info[i..],
                    value,
                    count,
                    &mut scratch.offsets,
                )?;
            }
        }
        scratch
            .format
            .parse_projected(format, sample, count + 1, Some(layout))?;
        let loc = self
            .convert_vcf_to_binary_for_callset(
                row,
                position,
                end,
                reference,
                alternates,
                id,
                &mut scratch.alt,
            )?
            .ok_or_else(|| invalid("Unmapped gVCF row"))?;
        if loc.end < loc.column {
            return Err(invalid("END precedes POS"));
        }
        cell.block_fields = None;
        cell.data.clear();
        cell.ends.clear();
        cell.data.reserve(192);
        cell.ends
            .reserve(6 + layout.info.len() + layout.format.len());
        cell.ends.push(0);
        for value in [
            loc.reference,
            loc.alternate,
            loc.id,
            &float(qual)?,
            &scratch.filters,
        ] {
            cell.push(value)?;
        }
        for (field, bytes) in layout.info.iter().zip(&scratch.info) {
            cell.push(if bytes.is_empty() {
                &field.missing
            } else {
                bytes
            })?;
        }
        let values = scratch.format.fields();
        for &i in &layout.format {
            cell.push(if i < values.len() {
                values[i]
            } else {
                &scratch.format.extra[i - values.len()]
            })?;
        }
        if capture {
            scratch.template = BlockTemplate::capture(layout, cell);
        }
        Ok((loc.column, loc.end))
    }
}
