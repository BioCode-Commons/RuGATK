//! GenomicsDB VariantFieldHandler integer sums and Number=R matrices.
//! Per-allele values use GenomicsDBMultiDVectorIdx byte offsets; never
//! reinterpret the payload as host-aligned integer slices.
use super::variant_operations::UNMAPPED;
use crate::genomicsdb::{
    query_variants::Call,
    vid_mapper::{Combine, InfoField},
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
struct Sum {
    valid: bool,
    rows: Vec<Vec<Option<i64>>>,
}
impl Sum {
    fn add(&mut self, i: usize, data: &[u8]) -> io::Result<()> {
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
            let n = i32::from_le_bytes(chunk.try_into().unwrap());
            if n == i32::MIN || n == i32::MIN + 1 {
                continue;
            }
            let old = sum.unwrap_or(0);
            *sum = Some(old.checked_add(i64::from(n)).ok_or_else(invalid)?);
            self.valid = true;
        }
        Ok(())
    }
}

pub(super) struct CombinedInfo<'a> {
    fields: &'a [InfoField],
    sums: Vec<Sum>,
}
pub(crate) enum CombinedValue {
    Integers(Vec<Option<i64>>),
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
                continue;
            }
            if !matches!(field.kind, Combine::AlleleSpecific { .. })
                && call.ints(field.slot).all(|v| v == i32::MAX)
            {
                continue;
            }
            if self.sums.len() <= index {
                self.sums.resize_with(index + 1, Sum::default);
            }
            let sum = &mut self.sums[index];
            match field.kind {
                Combine::Sum | Combine::ElementWise => sum.add(0, raw)?,
                Combine::AlleleSpecific { remap_non_ref, .. } => {
                    let matrix = Matrix::read(raw)?;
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
                        sum.add(i, row)?;
                    }
                }
            }
        }
        Ok(())
    }
    pub fn finish(self) -> AdditionalInfo {
        let mut entries = Vec::new();
        for (field, mut sum) in self.fields.iter().zip(self.sums) {
            if !sum.valid {
                continue;
            }
            let Combine::AlleleSpecific {
                separators: [outer, inner],
                ..
            } = field.kind
            else {
                entries.push((
                    field.name.clone(),
                    CombinedValue::Integers(sum.rows.pop().unwrap()),
                ));
                continue;
            };
            let mut out = Vec::new();
            for (i, row) in sum.rows.iter().enumerate() {
                if i != 0 {
                    out.push(outer);
                }
                for (j, value) in row.iter().enumerate() {
                    if j != 0 {
                        out.push(inner);
                    }
                    if let Some(n) = value {
                        write!(&mut out, "{n}").unwrap();
                    }
                }
            }
            entries.push((field.name.clone(), CombinedValue::Text(out)));
        }
        entries
    }
}
