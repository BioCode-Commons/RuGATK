//! One-sample INFO conversion for the GATK germline gVCF layout.
//! The names and order here follow the merged vid field definitions.
//! Numeric nulls in fixed-size arrays differ from BCF missing values.
use std::io::{self, ErrorKind};
const INT_NULL: [u8; 4] = i32::MAX.to_le_bytes();
const FLOAT_NULL: [u8; 4] = f32::MAX.to_le_bytes();

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}
pub(super) fn integer(value: &[u8]) -> io::Result<i32> {
    std::str::from_utf8(value)
        .ok()
        .and_then(|s| s.parse::<i32>().ok())
        .ok_or_else(|| invalid("Invalid VCF integer"))
}

pub(super) fn float(value: &[u8]) -> io::Result<[u8; 4]> {
    if value == b"." {
        return Ok(FLOAT_NULL);
    }
    // MLEAF may contain a literal NaN even when the field is present.
    // Keep the canonical quiet NaN distinct from BCF's 0x7f800001 sentinel.
    if value == b"NaN" {
        return Ok(0x7fc00000u32.to_le_bytes());
    }
    // The pinned HTSlib converts to a double before narrowing to float.
    let d = std::str::from_utf8(value)
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .ok_or_else(|| invalid("Invalid VCF float"))?;
    if !d.is_finite() {
        return Err(invalid("Non-finite VCF float"));
    }
    Ok((d as f32).to_le_bytes())
}

#[derive(Default)]
pub struct InfoFields {
    qual: [u8; 4],
    filters: Vec<u8>,
    depth: [u8; 4],
    base_q_rank_sum: [u8; 4],
    excess_het: [u8; 4],
    inbreeding_coeff: [u8; 4],
    mleac: Vec<u8>,
    mleaf: Vec<u8>,
    mq_rank_sum: [u8; 4],
    raw_mq_and_dp: [u8; 8],
    read_pos_rank_sum: [u8; 4],
}
impl InfoFields {
    /// The mapping is from FILTER names to global VidMapper field IDs.
    /// A missing INFO/END is represented separately from the computed end.
    pub fn parse(
        &mut self,
        qual: &[u8],
        filter: &[u8],
        info: &[u8],
        alternates: usize,
        filter_ids: &[(&str, i32)],
    ) -> io::Result<Option<i32>> {
        self.qual = float(qual)?;
        self.filters.clear();
        if filter != b"." {
            for key in filter.split(|&v| v == b';') {
                if key.is_empty() {
                    return Err(invalid("Empty VCF filter"));
                }
                let id = filter_ids
                    .iter()
                    .find(|(n, _)| n.as_bytes() == key)
                    .map(|(_, v)| *v)
                    .or_else(|| (key == b"PASS").then_some(-1))
                    .ok_or_else(|| invalid("Undeclared VCF filter"))?;
                self.filters.extend_from_slice(&id.to_le_bytes());
            }
        }
        self.depth = INT_NULL;
        self.base_q_rank_sum = FLOAT_NULL;
        self.excess_het = FLOAT_NULL;
        self.inbreeding_coeff = FLOAT_NULL;
        self.mleac.clear();
        self.mleaf.clear();
        self.mq_rank_sum = FLOAT_NULL;
        self.raw_mq_and_dp[..4].copy_from_slice(&INT_NULL);
        self.raw_mq_and_dp[4..].copy_from_slice(&INT_NULL);
        self.read_pos_rank_sum = FLOAT_NULL;
        if info == b"." {
            return Ok(None);
        }
        if let Some(v) = info.strip_prefix(b"END=") {
            if !v.contains(&b';') {
                return Ok(Some(integer(v)?));
            }
        }
        let mut end = None;
        for entry in info.split(|&v| v == b';') {
            let pos = entry
                .iter()
                .position(|&x| x == b'=')
                .ok_or_else(|| invalid("Unsupported VCF INFO flag"))?;
            let (key, value) = (&entry[..pos], &entry[pos + 1..]);
            if value == b"." {
                continue;
            }
            match key {
                b"END" => end = Some(integer(value)?),
                b"DP" => self.depth = integer(value)?.to_le_bytes(),
                b"BaseQRankSum" => self.base_q_rank_sum = float(value)?,
                b"ExcessHet" => self.excess_het = float(value)?,
                b"InbreedingCoeff" => self.inbreeding_coeff = float(value)?,
                b"MQRankSum" => self.mq_rank_sum = float(value)?,
                b"ReadPosRankSum" => self.read_pos_rank_sum = float(value)?,
                b"MLEAC" | b"MLEAF" => {
                    let is_count = key == b"MLEAC";
                    let dst = if is_count {
                        &mut self.mleac
                    } else {
                        &mut self.mleaf
                    };
                    for part in value.split(|&b| b == b',') {
                        let word = match (is_count, part) {
                            (true, b".") => i32::MIN.to_le_bytes(),
                            (false, b".") => 0x7f800001u32.to_le_bytes(),
                            (true, _) => integer(part)?.to_le_bytes(),
                            (false, _) => float(part)?,
                        };
                        dst.extend_from_slice(&word);
                    }
                    if dst.len() / 4 != alternates {
                        return Err(invalid("Invalid Number=A field length"));
                    }
                }
                b"RAW_MQandDP" => {
                    let mut it = value.split(|&v| v == b',');
                    for slot in self.raw_mq_and_dp.chunks_exact_mut(4) {
                        let part = it.next().ok_or_else(|| invalid("Short RAW_MQandDP"))?;
                        let n = if part == b"." {
                            i32::MIN
                        } else {
                            integer(part)?
                        };
                        slot.copy_from_slice(&n.to_le_bytes());
                    }
                    if it.next().is_some() {
                        return Err(invalid("Long RAW_MQandDP"));
                    }
                }
                _ => {
                    return Err(io::Error::new(
                        ErrorKind::Unsupported,
                        "Unsupported INFO field for germline gVCF layout",
                    ))
                }
            }
        }
        Ok(end)
    }

    pub fn fields(&self) -> [&[u8]; 11] {
        [
            &self.qual,
            &self.filters,
            &self.depth,
            &self.base_q_rank_sum,
            &self.excess_het,
            &self.inbreeding_coeff,
            &self.mleac,
            &self.mleaf,
            &self.mq_rank_sum,
            &self.raw_mq_and_dp,
            &self.read_pos_rank_sum,
        ]
    }
}
