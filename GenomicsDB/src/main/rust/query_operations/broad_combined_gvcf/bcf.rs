//! Uncompressed BCF for GenomicsDBQueryStream. The HTSJDK reader requests
//! BCF 2.1 without IDX and needs missing values instead of vector ends.
use super::{
    invalid, merge_id_field, text, Call, Info, Merged, AD, DP, DP_FORMAT, FORMAT, GQ, GT, MEDIANS,
    MIN_DP, MISSING, PGT, PID, PL, PS, RAW_MQ_AND_DP, SB, VECTOR_END,
};
use super::{CombinedValue, CORE_FIELDS};
use crate::genomicsdb::variant_array_schema::FieldType;
use std::collections::HashMap;
use std::io::{self, ErrorKind};

const END: usize = 0;
const INT8: u8 = 1;
const INT16: u8 = 2;
const INT32: u8 = 3;
const FLOAT: u8 = 5;
const CHAR: u8 = 7;
const MISSING_FLOAT: u32 = 0x7f80_0001;

fn int_size(value: usize) -> io::Result<i32> {
    i32::try_from(value).map_err(|_| invalid("BCF size exceeds INT32_MAX"))
}

// bcf_enc_int1, here used only with nonnegative dictionary indices,
// extended lengths, coordinates and read depths.
fn enc_int1(out: &mut Vec<u8>, n: i32) {
    if n <= i32::from(i8::MAX) {
        out.extend_from_slice(&[0x10 | INT8, n as u8]);
    } else if n <= i32::from(i16::MAX) {
        out.push(0x10 | INT16);
        out.extend_from_slice(&(n as i16).to_le_bytes());
    } else {
        out.push(0x10 | INT32);
        out.extend_from_slice(&n.to_le_bytes());
    }
}

fn enc_size(out: &mut Vec<u8>, n: usize, ty: u8) -> io::Result<()> {
    if n < 15 {
        out.push((n as u8) << 4 | ty);
    } else {
        out.push(0xf0 | ty);
        enc_int1(out, int_size(n)?);
    }
    Ok(())
}

fn enc_vchar(out: &mut Vec<u8>, value: &[u8]) -> io::Result<()> {
    enc_size(out, value.len(), CHAR)?;
    out.extend_from_slice(value);
    Ok(())
}

// bcf_enc_vint chooses a single storage type across all samples, even
// though the type descriptor specifies the width of just one sample.
fn enc_vint(out: &mut Vec<u8>, width: usize, values: &[i32]) -> io::Result<()> {
    let mut ty = INT8;
    for &n in values {
        if n == MISSING || n == VECTOR_END {
            continue;
        }
        if !(-32760..=32767).contains(&n) {
            ty = INT32;
            break;
        }
        if !(-120..=127).contains(&n) {
            ty = INT16;
        }
    }
    enc_size(out, width, ty)?;
    match ty {
        INT8 => out.extend(values.iter().map(|&n| match n {
            MISSING => 0x80,
            VECTOR_END => 0x81,
            _ => n as u8,
        })),
        INT16 => {
            for &n in values {
                let v = match n {
                    MISSING => i16::MIN,
                    VECTOR_END => i16::MIN + 1,
                    _ => n as i16,
                };
                out.extend_from_slice(&v.to_le_bytes());
            }
        }
        _ => {
            for n in values {
                out.extend_from_slice(&n.to_le_bytes());
            }
        }
    }
    Ok(())
}

// The GenomicsDB fork also has BCF_BT_INT64. HTSJDK BCF2Codec has no
// corresponding wire type. Never truncate an aggregate outside INT32.
fn info_integer(n: i64) -> io::Result<i32> {
    i32::try_from(n)
        .ok()
        .filter(|&v| v >= i32::MIN + 8)
        .ok_or_else(|| io::Error::new(ErrorKind::Unsupported, "64-bit INFO value in HTSJDK BCF"))
}

fn header_id(rest: &str) -> io::Result<&str> {
    rest.strip_prefix("ID=")
        .and_then(|line| line.split([',', '>']).next())
        .filter(|id| !id.is_empty() && !id.contains(['"', '\t']))
        .ok_or_else(|| invalid("Expected a canonical GenomicsDB BCF header ID"))
}

/// The keys use logical field indices of the germline projection. INFO/DP
/// and FORMAT/DP share a BCF dictionary entry but have separate declarations.
pub struct BcfWriter {
    header: Vec<u8>,
    rid: i32,
    samples: usize,
    keys: [Option<i32>; CORE_FIELDS],
    additional_keys: HashMap<String, i32>,
    format_keys: HashMap<String, i32>,
    info: Info,
    integers: Vec<i32>,
}

impl BcfWriter {
    /// Use the complete VCF header from read_query_metadata. The operator
    /// serializes it without IDX and rebuilds the dictionaries in input order.
    pub fn new(header: &str, contig: &str) -> io::Result<Self> {
        if !header.starts_with("##fileformat=VCFv")
            || !header.ends_with('\n')
            || header.contains(['\0', '\r'])
        {
            return Err(invalid("Invalid GenomicsDB VCF header"));
        }
        let mut ids = HashMap::from([("PASS", 0i32)]);
        let mut keys = [None; CORE_FIELDS];
        let mut additional_keys = HashMap::new();
        let mut format_keys = HashMap::new();
        let mut rid = None;
        let mut contigs = 0usize;
        let mut samples = 0;
        for line in header.lines() {
            if samples != 0 {
                return Err(invalid("Unexpected text after BCF column line"));
            }
            if let Some(rest) = line.strip_prefix("##contig=<") {
                if header_id(rest)? == contig && rid.replace(int_size(contigs)?).is_some() {
                    return Err(invalid("Duplicate BCF contig"));
                }
                contigs += 1;
                continue;
            }
            if let Some(names) =
                line.strip_prefix("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            {
                if names.is_empty() {
                    return Err(invalid("No samples in GenomicsDB BCF header"));
                }
                samples = names.split('\t').count();
                continue;
            }
            let (kind, rest) = if let Some(rest) = line.strip_prefix("##INFO=<") {
                ("INFO", rest)
            } else if let Some(rest) = line.strip_prefix("##FORMAT=<") {
                ("FORMAT", rest)
            } else if let Some(rest) = line.strip_prefix("##FILTER=<") {
                ("FILTER", rest)
            } else {
                continue;
            };
            let id = header_id(rest)?;
            let next = int_size(ids.len())?;
            let index = *ids.entry(id).or_insert(next);
            let field = match kind {
                "INFO" => match id {
                    "END" => Some(END),
                    "DP" => Some(DP),
                    "RAW_MQandDP" => Some(RAW_MQ_AND_DP),
                    _ => MEDIANS.iter().find_map(|&(field, name)| {
                        (name.strip_suffix(b"=") == Some(id.as_bytes())).then_some(field)
                    }),
                },
                "FORMAT" => FORMAT
                    .iter()
                    .find_map(|&(field, name)| (name == id.as_bytes()).then_some(field)),
                _ => None,
            };
            if let Some(field) = field {
                keys[field] = Some(index);
            } else if kind == "INFO" {
                additional_keys.insert(id.to_owned(), index);
            } else if kind == "FORMAT" {
                format_keys.insert(id.to_owned(), index);
            }
        }
        if samples == 0 || samples > 0x00ff_ffff {
            return Err(invalid("Invalid BCF sample count"));
        }
        let rid = rid.ok_or_else(|| invalid("Missing contig in BCF header"))?;
        let len = int_size(header.len())?
            .checked_add(1)
            .ok_or_else(|| invalid("BCF header too large"))?;
        let mut bytes = Vec::with_capacity(9 + len as usize);
        bytes.extend_from_slice(b"BCF\x02\x01");
        bytes.extend_from_slice(&len.to_le_bytes());
        bytes.extend_from_slice(header.as_bytes());
        bytes.push(0);
        Ok(Self {
            header: bytes,
            rid,
            samples,
            keys,
            additional_keys,
            format_keys,
            info: Info::default(),
            integers: Vec::new(),
        })
    }

    pub fn header(&self) -> &[u8] {
        &self.header
    }

    /// Append one complete record. Positions are inclusive and one-based.
    pub fn write_record(
        &mut self,
        out: &mut Vec<u8>,
        pos: i64,
        end: i64,
        calls: &[Option<Call>],
        merged: &Merged,
    ) -> io::Result<()> {
        let start = out.len();
        if let Err(error) = self.serialize(out, pos, end, calls, merged) {
            out.truncate(start);
            return Err(error);
        }
        Ok(())
    }

    fn serialize(
        &mut self,
        out: &mut Vec<u8>,
        pos: i64,
        end: i64,
        calls: &[Option<Call>],
        merged: &Merged,
    ) -> io::Result<()> {
        if calls.len() != self.samples
            || merged.samples.len() != self.samples
            || pos < 1
            || end < pos
            || end > i64::from(i32::MAX)
            || merged.reference.is_empty()
            || merged.alternates.len() >= u16::MAX as usize
        {
            return Err(invalid(
                "Invalid GenomicsDB BCF position, alleles or sample count",
            ));
        }
        let reference_block = merged.reference.len() == 1
            && merged.alternates.len() == 1
            && merged.alternates[0] == b"<NON_REF>";
        for values in &mut self.info.medians {
            values.clear();
        }
        self.info.raw = None;
        self.info.have_dp = false;
        self.info.depth = 0;
        let mut widths = [0usize; CORE_FIELDS];
        for (call, sample) in calls.iter().zip(&merged.samples) {
            let Some(call) = call else { continue };
            self.info.add(call, pos, reference_block)?;
            widths[GT] = widths[GT].max(sample.gt.len().div_ceil(2));
            widths[AD] = widths[AD].max(sample.ad.len());
            widths[PL] = widths[PL].max(sample.pl.len());
            for id in [DP_FORMAT, GQ, MIN_DP, PS] {
                if widths[id] == 0 && call.int(id).is_some() {
                    widths[id] = 1;
                }
            }
            for id in [PGT, PID] {
                if let Some(value) = text(call.field(id)) {
                    widths[id] = widths[id].max(value.len());
                }
            }
            if widths[SB] == 0 && call.ints(SB).any(|v| v != i32::MAX) {
                widths[SB] = 4;
            }
        }
        let id = merge_id_field(calls);
        let start = out.len();
        out.extend_from_slice(&[0; 32]);
        enc_vchar(out, if id.as_ref() == b"." { b"" } else { &id })?;
        enc_vchar(out, &merged.reference)?;
        for alt in &merged.alternates {
            enc_vchar(out, alt)?;
        }
        out.push(0); // empty FILTER, BCF_BT_NULL
        let mut n_info = self.handle_info_fields(out, pos, end)?;
        for (name, value) in &merged.additional_info {
            let key = self
                .additional_keys
                .get(name.as_ref())
                .ok_or_else(|| invalid("Missing extended INFO header"))?;
            enc_int1(out, *key);
            match value {
                CombinedValue::Text(data) => enc_vchar(out, data)?,
                CombinedValue::Floats(numbers) => {
                    enc_size(out, numbers.len(), FLOAT)?;
                    for n in numbers {
                        out.extend_from_slice(&n.map(f32::to_bits).unwrap_or(MISSING_FLOAT).to_le_bytes());
                    }
                }
                CombinedValue::Integers(numbers) => {
                    self.integers.clear();
                    for &n in numbers {
                        self.integers
                            .push(n.map(info_integer).transpose()?.unwrap_or(MISSING));
                    }
                    enc_vint(out, numbers.len(), &self.integers)?;
                }
            }
            n_info += 1;
            if n_info > u16::MAX as u32 {
                return Err(invalid("Too many BCF INFO fields"));
            }
        }
        let individual = out.len();
        let n_fmt = self.handle_format_fields(out, calls, merged, &widths)?;

        // HTSlib bcf_update_info(END) changes rlen, even when the reference
        // allele has a different length. Without END use the REF byte count.
        let rlen = if end > pos && self.keys[END].is_some() {
            (end - pos + 1) as i32
        } else {
            int_size(merged.reference.len())?
        };
        let words = [
            int_size(individual - start - 8)? as u32,
            int_size(out.len() - individual)? as u32,
            self.rid as u32,
            (pos - 1) as u32,
            rlen as u32,
            MISSING_FLOAT,
            ((merged.alternates.len() as u32 + 1) << 16) | n_info,
            (n_fmt << 24) | self.samples as u32,
        ];
        for (chunk, word) in out[start..start + 32].chunks_exact_mut(4).zip(words) {
            chunk.copy_from_slice(&word.to_le_bytes());
        }
        Ok(())
    }

    fn handle_info_fields(&mut self, out: &mut Vec<u8>, pos: i64, end: i64) -> io::Result<u32> {
        let mut count = 0;
        if let Some(key) = self.keys[END].filter(|_| end > pos) {
            enc_int1(out, key);
            enc_int1(out, end as i32);
            count += 1;
        }
        for ((field, _), values) in MEDIANS.iter().zip(&mut self.info.medians) {
            if *field == 14 {
                if let (Some(key), Some(pair)) = (self.keys[RAW_MQ_AND_DP], self.info.raw) {
                    let raw = [
                        pair[0].map(info_integer).transpose()?.unwrap_or(MISSING),
                        pair[1].map(info_integer).transpose()?.unwrap_or(MISSING),
                    ];
                    enc_int1(out, key);
                    enc_vint(out, raw.len(), &raw)?;
                    count += 1;
                }
            }
            let Some(key) = self.keys[*field].filter(|_| !values.is_empty()) else {
                continue;
            };
            // The wire value is the original float, never rounded via VCF.
            enc_int1(out, key);
            out.push(0x10 | FLOAT);
            out.extend_from_slice(&super::upper_median(values).to_le_bytes());
            count += 1;
        }
        if let Some(key) = self.keys[DP].filter(|_| self.info.have_dp && self.info.depth > 0) {
            enc_int1(out, key);
            enc_int1(out, info_integer(self.info.depth)?);
            count += 1;
        }
        Ok(count)
    }

    fn handle_format_fields(
        &mut self,
        out: &mut Vec<u8>,
        calls: &[Option<Call>],
        merged: &Merged,
        widths: &[usize; CORE_FIELDS],
    ) -> io::Result<u32> {
        let mut count = 0;
        for (field, _) in FORMAT {
            let width = widths[field];
            let Some(key) = self.keys[field].filter(|_| width != 0) else {
                continue;
            };
            let total = width
                .checked_mul(self.samples)
                .filter(|&n| n <= i32::MAX as usize)
                .ok_or_else(|| invalid("GenomicsDB BCF FORMAT field too large"))?;
            enc_int1(out, key);
            count += 1;
            // collect_and_extend_fields uses vector-end bytes (NUL) for
            // strings and BCF missing values for every unused integer slot.
            if matches!(field, PGT | PID) {
                enc_size(out, width, CHAR)?;
                out.try_reserve(total).map_err(io::Error::other)?;
                for call in calls {
                    let value = call
                        .as_ref()
                        .and_then(|c| text(c.field(field)))
                        .unwrap_or_default();
                    out.extend_from_slice(value);
                    out.resize(out.len() + width - value.len(), 0);
                }
                continue;
            }
            let ints = &mut self.integers;
            ints.clear();
            ints.try_reserve(total).map_err(io::Error::other)?;
            for (call, sample) in calls.iter().zip(&merged.samples) {
                let limit = ints.len() + width;
                if let Some(call) = call {
                    match field {
                        GT if call.int(GQ) == Some(0) && sample.pl.first() == Some(&0) => {
                            // The C++ post-pass stops at vector ends. The Java
                            // stream uses missing padding, so it clears all slots.
                            ints.resize(limit, 0);
                        }
                        GT => append_gt(ints, &sample.gt)?,
                        AD => ints.extend_from_slice(&sample.ad),
                        PL => ints.extend_from_slice(&sample.pl),
                        SB => {
                            if call.ints(SB).any(|v| v != i32::MAX) {
                                if call.ints(SB).len() != width {
                                    return Err(invalid("Invalid GenomicsDB SB width"));
                                }
                                ints.extend(call.ints(SB));
                            }
                        }
                        _ => ints.push(call.int(field).unwrap_or(MISSING)),
                    }
                } else if field == GT {
                    ints.push(0);
                }
                ints.resize(limit, MISSING);
            }
            enc_vint(out, width, ints)?;
        }
        for col in merged.formats.iter().filter(|c| c.width > 0) {
            let key = self.format_keys.get(&*col.field.name)
                .ok_or_else(|| invalid("Missing BCF FORMAT declaration"))?;
            let width = col.width;
            let total = width.checked_mul(self.samples)
                .filter(|&n| n <= i32::MAX as usize)
                .ok_or_else(|| invalid("GenomicsDB BCF FORMAT field too large"))?;
            enc_int1(out, *key);
            count += 1;
            if count > u8::MAX as u32 {
                return Err(invalid("Too many BCF FORMAT fields"));
            }
            match col.field.kind {
                FieldType::Int32 => {
                    let ints = &mut self.integers;
                    ints.clear();
                    ints.try_reserve(total).map_err(io::Error::other)?;
                    for row in 0..self.samples {
                        let end = ints.len() + width;
                        ints.extend_from_slice(col.row(row));
                        ints.resize(end, MISSING);
                    }
                    enc_vint(out, width, ints)?;
                }
                FieldType::Float32 => {
                    enc_size(out, width, FLOAT)?;
                    out.try_reserve(total.checked_mul(4).ok_or_else(|| invalid("BCF float overflow"))?)
                        .map_err(io::Error::other)?;
                    for row in 0..self.samples {
                        let values = col.row(row);
                        for v in values {
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                        for _ in values.len()..width {
                            out.extend_from_slice(&MISSING_FLOAT.to_le_bytes());
                        }
                    }
                }
                FieldType::Char => {
                    enc_size(out, width, CHAR)?;
                    out.try_reserve(total).map_err(io::Error::other)?;
                    for row in 0..self.samples {
                        let values = col.row(row);
                        out.extend(values.iter().map(|&v| v as u8));
                        out.resize(out.len() + width - values.len(), 0);
                    }
                }
                _ => return Err(invalid("Unsupported BCF FORMAT storage type")),
            }
        }
        Ok(count)
    }
}

fn append_gt(ints: &mut Vec<i32>, gt: &[i32]) -> io::Result<()> {
    if gt.is_empty() {
        // First GT slot is a no-call even for an entirely absent genotype.
        ints.push(0);
    } else {
        if gt.len() % 2 == 0 {
            return Err(invalid("Expected interleaved GT alleles and phase flags"));
        }
        for i in (0..gt.len()).step_by(2) {
            let phase = i32::from(i != 0 && gt[i - 1] > 0);
            if !(-1..=u16::MAX as i32).contains(&gt[i]) {
                return Err(invalid("Invalid remapped BCF GT allele"));
            }
            ints.push(((gt[i] + 1) << 1) | phase);
        }
    }
    Ok(())
}
