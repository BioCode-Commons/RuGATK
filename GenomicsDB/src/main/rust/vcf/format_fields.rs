//! Single-callset FORMAT conversion for GenomicsDB 1.5.5.
//! Mirrors VCF2Binary::convert_field_to_tiledb with GT phasing enabled.
use crate::genomicsdb::{
    variant_array_schema::FieldType,
    vid_mapper::{FormatField, ImportLayout},
};
use std::io::{self, ErrorKind};

const BCF_INT32_MISSING: i32 = i32::MIN;
const BCF_MIN_BT_INT32: i32 = i32::MIN + 8;
const TILEDB_EMPTY_INT32: i32 = i32::MAX;

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

/// Reuse the storage for successive single-sample records with the same schema.
#[derive(Default)]
pub struct FormatFields {
    values: [Vec<u8>; 10],
    pub(super) extra: Vec<Vec<u8>>,
    seen: Vec<bool>,
}

impl FormatFields {
    pub fn new() -> Self {
        Self::default()
    }

    /// Accept the two VCF columns without their tab or line terminator.
    /// On failure all ten slices are empty, including any previous record.
    pub fn parse(&mut self, format: &[u8], sample: &[u8], allele_count: usize) -> io::Result<()> {
        self.parse_projected(format, sample, allele_count, None)
    }

    #[inline]
    pub(super) fn parse_projected(
        &mut self,
        format: &[u8],
        sample: &[u8],
        allele_count: usize,
        layout: Option<&ImportLayout>,
    ) -> io::Result<()> {
        for field in &mut self.values {
            field.clear();
        }
        let size = layout.map_or(0, |l| l.format_extra.len());
        self.extra.resize_with(size, Vec::new);
        self.seen.resize(size, false);
        self.seen.fill(false);
        for bytes in &mut self.extra {
            bytes.clear();
        }
        if let Err(error) = self.convert(format, sample, allele_count, layout) {
            for bytes in &mut self.extra {
                bytes.clear();
            }
            for field in &mut self.values {
                field.clear();
            }
            return Err(error);
        }
        Ok(())
    }

    /// AD, DP_FORMAT, GQ, GT, MIN_DP, PGT, PID, PL, PS, SB in schema order.
    /// Integers are little-endian i32. Variable fields omit the length prefix.
    pub fn fields(&self) -> [&[u8]; 10] {
        self.values.each_ref().map(Vec::as_slice)
    }

    fn convert(
        &mut self,
        format: &[u8],
        sample: &[u8],
        allele_count: usize,
        layout: Option<&ImportLayout>,
    ) -> io::Result<()> {
        if allele_count == 0 {
            return Err(invalid("Expected at least one allele"));
        }
        let mut columns = [None; 10];
        let allowed = layout.map_or(u16::MAX, |l| l.allowed_format);
        if format != b"." || sample != b"." {
            let mut values = sample.split(|&c| c == b':');
            for key in format.split(|&c| c == b':') {
                // VCFEncoder may omit trailing missing values from the sample.
                let value = match values.next() {
                    Some(b"") => return Err(invalid("Empty FORMAT value")),
                    Some(value) => value,
                    None => &[][..],
                };
                let index = match key {
                    b"AD" => 0,
                    b"DP" => 1,
                    b"GQ" => 2,
                    b"GT" => 3,
                    b"MIN_DP" => 4,
                    b"PGT" => 5,
                    b"PID" => 6,
                    b"PL" => 7,
                    b"PS" => 8,
                    b"SB" => 9,
                    _ => {
                        let schema = layout.ok_or_else(|| invalid("Unsupported FORMAT field"))?;
                        let &i = schema.format_indices.get(key)
                            .ok_or_else(|| invalid("Undeclared FORMAT field"))?;
                        if std::mem::replace(&mut self.seen[i], true) {
                            return Err(invalid("Duplicate FORMAT field"));
                        }
                        encode_field(&mut self.extra[i], value, &schema.format_extra[i])?;
                        continue;
                    }
                };
                if allowed & (1 << index) == 0 {
                    return Err(invalid("Undeclared FORMAT field"));
                }
                if columns[index].is_some() {
                    return Err(invalid("Duplicate FORMAT field"));
                }
                columns[index] = Some(value);
            }
            if values.next().is_some() {
                return Err(invalid("More sample values than FORMAT fields"));
            }
        }

        if let Some(schema) = layout {
            for (i, field) in schema.format_extra.iter().enumerate() {
                if !self.seen[i] && field.width.is_some() {
                    encode_field(&mut self.extra[i], &[], field)?;
                }
            }
        }
        let [ad, dp, gq, gt, min_dp, pgt, pid, pl, ps, sb] = columns.map(Option::unwrap_or_default);
        let [ad_out, dp_out, gq_out, gt_out, min_dp_out, pgt_out, pid_out, pl_out, ps_out, sb_out] =
            &mut self.values;
        integers(ad_out, ad, 0)?;
        if !ad_out.is_empty() && ad_out.len() / 4 != allele_count {
            return Err(invalid("FORMAT/AD length differs from allele count"));
        }
        integers(dp_out, dp, 1)?;
        integers(gq_out, gq, 1)?;
        genotype(gt_out, gt, allele_count)?;
        integers(min_dp_out, min_dp, 1)?;
        string(pgt_out, pgt)?;
        string(pid_out, pid)?;
        // Like VCF2Binary, do not infer ploidy to validate Number=G.
        integers(pl_out, pl, 0)?;
        integers(ps_out, ps, 1)?;
        integers(sb_out, sb, 4)
    }
}

fn encode_field(out: &mut Vec<u8>, value: &[u8], field: &FormatField) -> io::Result<()> {
    let width = field.width.unwrap_or(0);
    match field.kind {
        FieldType::Int32 => integers(out, value, width),
        FieldType::Char => string(out, value),
        FieldType::Float32 => {
            if value.is_empty() || value == b"." {
                for _ in 0..width {
                    out.extend_from_slice(&f32::MAX.to_le_bytes());
                }
            } else {
                for item in value.split(|&c| c == b',') {
                    let bytes = if item == b"." {
                        0x7f80_0001u32.to_le_bytes()
                    } else {
                        super::info_fields::float(item)?
                    };
                    out.extend_from_slice(&bytes);
                }
                if width != 0 && out.len() / 4 != width {
                    return Err(invalid("Incorrect fixed-length float FORMAT field size"));
                }
            }
            Ok(())
        }
        _ => Err(invalid("Unsupported FORMAT storage type")),
    }
}

fn integer(bytes: &[u8]) -> io::Result<i32> {
    std::str::from_utf8(bytes)
        .ok()
        .and_then(|s| s.parse::<i32>().ok())
        .filter(|&n| n >= BCF_MIN_BT_INT32)
        .ok_or_else(|| invalid("Invalid or unsupported FORMAT integer"))
}

// A single missing value is a null field. Within a multi-element vector
// HTSlib's BCF missing sentinel passes through to TileDB unchanged.
fn integers(out: &mut Vec<u8>, value: &[u8], fixed_count: usize) -> io::Result<()> {
    if value.is_empty() || value == b"." {
        for _ in 0..fixed_count {
            out.extend_from_slice(&TILEDB_EMPTY_INT32.to_le_bytes());
        }
        return Ok(());
    }
    for element in value.split(|&c| c == b',') {
        let n = if element == b"." {
            BCF_INT32_MISSING
        } else {
            integer(element)?
        };
        out.extend_from_slice(&n.to_le_bytes());
    }
    if fixed_count != 0 && out.len() / 4 != fixed_count {
        return Err(invalid("Incorrect fixed-length FORMAT field size"));
    }
    Ok(())
}

fn string(out: &mut Vec<u8>, value: &[u8]) -> io::Result<()> {
    // HTSlib stores an explicit VCF '.' literally for these string fields.
    // A field omitted from the single sample has zero stored bytes.
    if !value.iter().all(u8::is_ascii_graphic) {
        return Err(invalid("Unsupported FORMAT string character"));
    }
    out.extend_from_slice(value);
    Ok(())
}

fn genotype(out: &mut Vec<u8>, value: &[u8], allele_count: usize) -> io::Result<()> {
    if value.is_empty() {
        return Ok(());
    }
    // Store the phase bit immediately before each allele after the first.
    let mut start = 0;
    for (i, &c) in value.iter().enumerate() {
        if c == b'/' || c == b'|' {
            allele(out, &value[start..i], allele_count)?;
            out.extend_from_slice(&i32::from(c == b'|').to_le_bytes());
            start = i + 1;
        }
    }
    allele(out, &value[start..], allele_count)
}

fn allele(out: &mut Vec<u8>, token: &[u8], allele_count: usize) -> io::Result<()> {
    let index = if token == b"." {
        -1
    } else {
        if !token.iter().all(u8::is_ascii_digit) {
            return Err(invalid("Invalid GT allele"));
        }
        let n = integer(token)?;
        if n as usize >= allele_count || n > (i32::MAX >> 1) - 1 {
            return Err(invalid("GT allele index out of range"));
        }
        n
    };
    out.extend_from_slice(&index.to_le_bytes());
    Ok(())
}
