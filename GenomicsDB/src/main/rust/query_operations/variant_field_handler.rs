//! GenomicsDB VariantFieldHandler numeric sums and Number=R matrices.
//! Per-allele values use GenomicsDBMultiDVectorIdx byte offsets; never
//! reinterpret the payload as host-aligned integer slices.
use super::variant_operations::UNMAPPED;
use crate::genomicsdb::{
    query_variants::Call,
    vid_mapper::{AlleleValues, Combine, InfoField},
};
use std::io::{self, ErrorKind, Write};

fn invalid() -> io::Error {
    io::Error::new(
        ErrorKind::InvalidData,
        "Invalid GenomicsDB vector dimensions or offset table",
    )
}

struct Matrix<'a> {
    values: &'a [u8],
    offsets: &'a [u8],
}
fn size(bytes: &[u8]) -> io::Result<usize> {
    let raw = bytes.get(..8).ok_or_else(invalid)?;
    usize::try_from(u64::from_le_bytes(raw.try_into().unwrap())).map_err(|_| invalid())
}
impl<'a> Matrix<'a> {
    fn read(raw: &'a [u8]) -> io::Result<Self> {
        let bytes = size(raw)?;
        let (values, index) = raw[8..].split_at_checked(bytes).ok_or_else(invalid)?;
        let rows = size(index)?;
        let offsets = &index[8..];
        if offsets.len() % 8 != 0
            || rows.checked_add(1) != Some(offsets.len() / 8)
            || size(offsets)? != 0
        {
            return Err(invalid());
        }
        let mut prev = 0;
        for word in offsets.chunks_exact(8) {
            let next = size(word)?;
            if next > values.len() || next < prev || next % 4 != 0 {
                return Err(invalid());
            }
            prev = next;
        }
        if prev != values.len() {
            return Err(invalid());
        }
        Ok(Self { values, offsets })
    }
    fn row(&self, i: usize) -> io::Result<&[u8]> {
        if i >= self.offsets.len() / 8 - 1 {
            return Err(invalid());
        }
        let pair = &self.offsets[i * 8..];
        Ok(&self.values[size(pair)?..size(&pair[8..])?])
    }
}

#[derive(Default)]
struct Sum<T> {
    valid: bool,
    rows: Vec<Vec<Option<T>>>,
}
impl<T: Copy> Sum<T> {
    fn add(
        &mut self,
        i: usize,
        data: &[u8],
        combine: impl Fn(Option<T>, [u8; 4]) -> io::Result<Option<T>>,
    ) -> io::Result<()> {
        if data.len() % 4 != 0 {
            return Err(invalid());
        }
        if self.rows.len() <= i {
            self.rows.resize_with(i + 1, Vec::new);
        }
        let row = &mut self.rows[i];
        if row.len() < data.len() / 4 {
            row.resize(data.len() / 4, None);
        }
        for (sum, chunk) in row.iter_mut().zip(data.chunks_exact(4)) {
            if let Some(value) = combine(*sum, chunk.try_into().unwrap())? {
                *sum = Some(value);
                self.valid = true;
            }
        }
        Ok(())
    }

    fn stringify(&self, [outer, inner]: [u8; 2], emit: impl Fn(&mut Vec<u8>, T)) -> Vec<u8> {
        let mut out = Vec::new();
        for (i, row) in self.rows.iter().enumerate() {
            if i != 0 {
                out.push(outer);
            }
            for (j, value) in row.iter().enumerate() {
                if j != 0 {
                    out.push(inner);
                }
                if let Some(n) = value {
                    emit(&mut out, *n);
                }
            }
        }
        out
    }
}

fn integer(old: Option<i64>, chunk: [u8; 4]) -> io::Result<Option<i64>> {
    let n = i32::from_le_bytes(chunk);
    if n == i32::MIN || n == i32::MIN + 1 {
        return Ok(None);
    }
    old.unwrap_or(0)
        .checked_add(i64::from(n))
        .map(Some)
        .ok_or_else(invalid)
}

fn float(old: Option<f32>, chunk: [u8; 4]) -> io::Result<Option<f32>> {
    let n = f32::from_le_bytes(chunk);
    // BCF missing and vector-end are distinct from ordinary NaN values.
    if matches!(n.to_bits(), 0x7f80_0001 | 0x7f80_0002) {
        return Ok(None);
    }
    if !n.is_finite() {
        return Err(invalid());
    }
    // VariantFieldHandler<float> adds in sample order at float precision.
    Ok(Some(old.map_or(n, |v| v + n)))
}

// The scalar C++ get_valid_sum starts at positive zero and performs each
// addition in DataType (float), unlike an f64 accumulator cast at the end.
fn scalar_float(old: Option<f32>, chunk: [u8; 4]) -> io::Result<Option<f32>> {
    Ok(float(None, chunk)?.map(|n| old.unwrap_or(0.0) + n))
}

/// HistogramFieldHandler<float, int, int64_t>. Keep each allele's bins
/// sorted by numeric value, preserving the first key on a signed-zero tie.
#[derive(Default)]
struct Histograms(Vec<Vec<(f32, i64)>>);

impl Histograms {
    fn add(&mut self, i: usize, keys: &[u8], counts: &[u8]) -> io::Result<()> {
        if keys.len() != counts.len() {
            return Err(invalid());
        }
        if self.0.len() <= i {
            self.0.resize_with(i + 1, Vec::new);
        }
        let bins = &mut self.0[i];
        for (key, count) in keys.chunks_exact(4).zip(counts.chunks_exact(4)) {
            if let (Some(key), Some(n)) = (
                float(None, key.try_into().unwrap())?,
                integer(None, count.try_into().unwrap())?,
            ) {
                match bins.binary_search_by(|(k, _)| k.partial_cmp(&key).unwrap()) {
                    Ok(index) => {
                        let total = &mut bins[index].1;
                        *total = total.checked_add(n).ok_or_else(invalid)?;
                    }
                    Err(index) => bins.insert(index, (key, n)),
                }
            }
        }
        Ok(())
    }

    fn stringify(&self, [outer, inner]: [u8; 2]) -> Vec<u8> {
        let mut out = Vec::new();
        for (i, bins) in self.0.iter().enumerate() {
            if i != 0 {
                out.push(outer);
            }
            for (j, (key, count)) in bins.iter().enumerate() {
                if j != 0 {
                    out.push(inner);
                }
                write!(&mut out, "{key:.3}{}{count}", char::from(inner)).unwrap();
            }
        }
        out
    }
}

enum Accumulator {
    Integers(Sum<i64>),
    Floats(Sum<f32>),
    Bins(Histograms),
}

impl Accumulator {
    fn new(kind: Combine) -> Self {
        match kind {
            Combine::FloatSum => Self::Floats(Sum::default()),
            Combine::AlleleSpecific {
                values: AlleleValues::Float,
                ..
            } => Self::Floats(Sum::default()),
            Combine::AlleleSpecific {
                values: AlleleValues::Histogram,
                ..
            } => Self::Bins(Histograms::default()),
            _ => Self::Integers(Sum::default()),
        }
    }
}

pub(super) struct CombinedInfo<'a> {
    fields: &'a [InfoField],
    sums: Vec<Option<Accumulator>>,
}
pub(crate) enum CombinedValue {
    Integers(Vec<Option<i64>>),
    Floats(Vec<Option<f32>>),
    Text(Vec<u8>),
}
pub(crate) type AdditionalInfo = Vec<(std::sync::Arc<str>, CombinedValue)>;
impl<'a> CombinedInfo<'a> {
    pub fn new(fields: &'a [InfoField]) -> Self {
        Self {
            fields,
            sums: Vec::new(),
        }
    }
    pub fn add(
        &mut self,
        call: &Call,
        reverse: &[usize],
        non_ref: Option<usize>,
    ) -> io::Result<()> {
        for (index, field) in self.fields.iter().enumerate() {
            let raw = call.field(field.slot);
            // Empty variable-length vectors and TileDB's all-maximum
            // sentinel for fixed integers represent absent attributes.
            if raw.is_empty() {
                if matches!(
                    field.kind,
                    Combine::AlleleSpecific {
                        values: AlleleValues::Histogram,
                        ..
                    }
                ) && !call.field(field.slot + 1).is_empty()
                {
                    return Err(invalid());
                }
                continue;
            }
            // Fixed float attributes have a different TileDB fill sentinel
            // from integers. Do not interpret f32::MAX as an enormous value.
            let absent = match field.kind {
                Combine::FloatSum => raw == f32::MAX.to_le_bytes(),
                Combine::Sum | Combine::ElementWise => {
                    call.ints(field.slot).all(|v| v == i32::MAX)
                }
                Combine::AlleleSpecific { .. } => false,
            };
            if absent {
                continue;
            }
            if self.sums.len() <= index {
                self.sums.resize_with(index + 1, || None);
            }
            let sum = self.sums[index].get_or_insert_with(|| Accumulator::new(field.kind));
            match field.kind {
                Combine::FloatSum => {
                    if raw.len() != 4 {
                        return Err(invalid());
                    }
                    let Accumulator::Floats(s) = sum else {
                        return Err(invalid());
                    };
                    s.add(0, raw, scalar_float)?;
                }
                Combine::Sum | Combine::ElementWise => {
                    let Accumulator::Integers(s) = sum else {
                        return Err(invalid());
                    };
                    s.add(0, raw, integer)?;
                }
                Combine::AlleleSpecific { remap_non_ref, .. } => {
                    let matrix = Matrix::read(raw)?;
                    let counts = if matches!(sum, Accumulator::Bins(_)) {
                        let other = Matrix::read(call.field(field.slot + 1))?;
                        // The two tuple members have identical 4-byte element sizes.
                        if matrix.offsets != other.offsets {
                            return Err(invalid());
                        }
                        Some(other)
                    } else {
                        None
                    };
                    for (i, &mapped) in reverse.iter().enumerate() {
                        let source = if mapped == UNMAPPED {
                            non_ref.filter(|_| remap_non_ref)
                        } else {
                            Some(mapped)
                        };
                        let row = match source {
                            Some(n) => matrix.row(n)?,
                            None => &[],
                        };
                        match sum {
                            Accumulator::Integers(s) => s.add(i, row, integer)?,
                            Accumulator::Floats(s) => s.add(i, row, float)?,
                            Accumulator::Bins(s) => {
                                let weights = match source {
                                    Some(n) => counts.as_ref().ok_or_else(invalid)?.row(n)?,
                                    None => &[],
                                };
                                s.add(i, row, weights)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
    pub fn finish(self) -> AdditionalInfo {
        let mut entries = Vec::new();
        for (field, sum) in self.fields.iter().zip(self.sums) {
            let Some(sum) = sum else { continue };
            let value = match sum {
                Accumulator::Integers(mut s) if s.valid => {
                    if let Combine::AlleleSpecific { separators, .. } = field.kind {
                        CombinedValue::Text(
                            s.stringify(separators, |out, n| write!(out, "{n}").unwrap()),
                        )
                    } else {
                        CombinedValue::Integers(s.rows.pop().unwrap())
                    }
                }
                Accumulator::Floats(mut s) if s.valid => {
                    if let Combine::AlleleSpecific { separators, .. } = field.kind {
                        CombinedValue::Text(
                            s.stringify(separators, |out, n| write!(out, "{n:.3}").unwrap()),
                        )
                    } else {
                        CombinedValue::Floats(s.rows.pop().unwrap())
                    }
                }
                // The C++ histogram handler emits empty allele slots even
                // when all bins were missing, if a field was present.
                Accumulator::Bins(s) => {
                    let Combine::AlleleSpecific { separators, .. } = field.kind else {
                        unreachable!()
                    };
                    CombinedValue::Text(s.stringify(separators))
                }
                _ => continue,
            };
            entries.push((field.name.clone(), value));
        }
        entries
    }
}

#[cfg(test)]
mod scalar_float_tests {
    use super::*;

    #[test]
    fn scalar_sum_rounds_after_each_sample_instead_of_accumulating_in_double() {
        let mut sum = Sum::<f32>::default();
        for value in [16_777_216.0_f32, 1.0, 1.0] {
            sum.add(0, &value.to_le_bytes(), scalar_float).unwrap();
        }
        assert!(sum.valid);
        assert_eq!(sum.rows[0][0], Some(16_777_216.0));
        assert_ne!(sum.rows[0][0], Some((16_777_216.0_f64 + 1.0 + 1.0) as f32));
    }

    #[test]
    fn scalar_sum_skips_bcf_missing_and_vector_end_without_adding_nan() {
        let mut sum = Sum::<f32>::default();
        sum.add(0, &0x7f80_0001_u32.to_le_bytes(), scalar_float).unwrap();
        sum.add(0, &0x7f80_0002_u32.to_le_bytes(), scalar_float).unwrap();
        assert!(!sum.valid);
        sum.add(0, &12.5_f32.to_le_bytes(), scalar_float).unwrap();
        sum.add(0, &0x7f80_0001_u32.to_le_bytes(), scalar_float).unwrap();
        sum.add(0, &0.25_f32.to_le_bytes(), scalar_float).unwrap();
        assert_eq!(sum.rows[0][0], Some(12.75));
    }

    #[test]
    fn scalar_sum_starts_at_positive_zero_as_the_upstream_accumulator_does() {
        let value = scalar_float(None, (-0.0_f32).to_le_bytes()).unwrap().unwrap();
        assert_eq!(value.to_bits(), 0.0_f32.to_bits());
    }
}
