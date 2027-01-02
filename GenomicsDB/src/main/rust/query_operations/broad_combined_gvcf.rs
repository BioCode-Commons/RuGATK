//! GenomicsDB 1.5.5 BroadCombinedGVCFOperator for the local germline layout.
//! The scanner supplies the active calls in row order and resolves REF=N.
//! VariantOperations supplies remapped GT, AD and PL, including GT no-calls.
pub mod bcf;
use super::variant_field_handler::{AdditionalInfo, CombinedValue};
use super::variant_operations::{spanning, FormatColumn, Merged};
use crate::genomicsdb::variant_array_schema::FieldType;
use crate::genomicsdb::{query_variants::Call, vid_mapper::OPTIONAL_MEDIANS};
use std::io::{self, ErrorKind};

const ID: usize = 3;
const DP: usize = 6;
const RAW_MQ_AND_DP: usize = 13;
const AD: usize = 15;
const DP_FORMAT: usize = 16;
const GQ: usize = 17;
const GT: usize = 18;
const MIN_DP: usize = 19;
const PGT: usize = 20;
const PID: usize = 21;
const PL: usize = 22;
const PS: usize = 23;
const SB: usize = 24;
const CORE_FIELDS: usize = SB + 1 + OPTIONAL_MEDIANS.len();
const MISSING: i32 = i32::MIN;
const VECTOR_END: i32 = i32::MIN + 1;
const MEDIANS: [(usize, &[u8]); 4 + OPTIONAL_MEDIANS.len()] = [
    (7, b"BaseQRankSum="),
    (SB + 1, b"ClippingRankSum="),
    (8, b"ExcessHet="),
    (SB + 2, b"MQ="),
    (12, b"MQRankSum="),
    (14, b"ReadPosRankSum="),
];
const FORMAT: [(usize, &[u8]); 10] = [
    (GT, b"GT"),
    (AD, b"AD"),
    (GQ, b"GQ"),
    (MIN_DP, b"MIN_DP"),
    (PGT, b"PGT"),
    (PID, b"PID"),
    (PL, b"PL"),
    (PS, b"PS"),
    (SB, b"SB"),
    (DP_FORMAT, b"DP"),
];

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn integer(out: &mut Vec<u8>, value: i64) {
    if value < 0 {
        out.push(b'-');
    }
    let mut n = value.unsigned_abs();
    if n < 10 {
        out.push(b'0' + n as u8);
        return;
    }
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    while n > 0 {
        i -= 1;
        buf[i] = b'0' + (n % 10) as u8;
        n /= 10;
    }
    out.extend_from_slice(&buf[i..]);
}

// HTSlib kputd first promotes the stored float to double. Its ordinary
// decimal path rounds at six significant digits and strips fractional zeros.
fn kputd(out: &mut Vec<u8>, value: f32) -> io::Result<()> {
    if value.is_sign_negative() {
        out.push(b'-');
    }
    let d = f64::from(value).abs();
    if d == 0.0 {
        out.push(b'0');
    } else if !(0.0001..=999999.0).contains(&d) {
        use std::ffi::{c_char, c_int};
        unsafe extern "C" {
            fn snprintf(buf: *mut c_char, len: usize, format: *const c_char, ...) -> c_int;
        }
        let mut buf = [0u8; 64];
        // SAFETY: the buffer is writable for len bytes, the fixed format
        // is NUL-terminated and its sole variadic argument is a C double.
        let n = unsafe { snprintf(buf.as_mut_ptr().cast(), buf.len(), c"%#g".as_ptr(), d) };
        if n <= 0 || n as usize >= buf.len() {
            return Err(invalid("Failed to format GenomicsDB INFO float"));
        }
        out.extend_from_slice(&buf[..n as usize]);
    } else {
        let mut places = 9;
        let mut factor = 10u64;
        for limit in [0.001, 0.01, 0.1, 1., 10., 100., 1000., 10000., 100000.] {
            if d < limit {
                break;
            }
            places -= 1;
            factor *= 10;
        }
        let mut n = ((d * 1e10) as u64 + factor / 2) / factor;
        while places > 0 && n % 10 == 0 {
            places -= 1;
            n /= 10;
        }
        let mut fraction = [0u8; 9];
        for digit in fraction[..places].iter_mut().rev() {
            *digit = b'0' + (n % 10) as u8;
            n /= 10;
        }
        integer(out, n as i64);
        if places > 0 {
            out.push(b'.');
            out.extend_from_slice(&fraction[..places]);
        } else {
            // The GenomicsDB HTSlib fork keeps one digit after the point
            // on nonzero integral values. Zero itself was handled above.
            out.extend_from_slice(b".0");
        }
    }
    Ok(())
}

// The release reader selects the upper middle with libstdc++ nth_element.
// Numeric ordering equates the two signed zeros. Their sign still reaches
// both text and binary outputs, so preserve the selector's tie order.
fn upper_median(values: &mut [f32]) -> f32 {
    let mid = values.len() / 2;
    let compare = |a: &f32, b: &f32| a.partial_cmp(b).unwrap(); // Info::add rejects NaN.
    if values.len() <= 3 {
        values.sort_by(compare);
        return values[mid];
    }
    if values.iter().any(|x| x.to_bits() == (-0.0f32).to_bits())
        && values.iter().any(|x| x.to_bits() == 0)
    {
        return select_with_zero_ties(values, mid);
    }
    *values.select_nth_unstable_by(mid, compare).1
}

fn select_with_zero_ties(mut a: &mut [f32], mut k: usize) -> f32 {
    let mut budget = 2 * a.len().ilog2();
    while a.len() > 3 {
        if budget == 0 {
            // A max heap of the k + 1 smallest elements exposes the kth at its root.
            let (heap, rest) = a.split_at_mut(k + 1);
            for i in (0..heap.len() / 2).rev() {
                let item = heap[i];
                adjust_heap(heap, i, item);
            }
            for &item in rest.iter() {
                if item < heap[0] {
                    adjust_heap(heap, 0, item);
                }
            }
            return heap[0];
        }
        budget -= 1;
        let (x, y, z) = (1, a.len() / 2, a.len() - 1);
        let (lo, hi) = if a[x] < a[y] { (x, y) } else { (y, x) };
        let pivot = if a[hi] < a[z] {
            hi
        } else if a[lo] < a[z] {
            z
        } else {
            lo
        };
        a.swap(0, pivot);
        let (mut left, mut right) = (1, a.len() - 1);
        loop {
            while a[left] < a[0] {
                left += 1;
            }
            while a[right] > a[0] {
                right -= 1;
            }
            if left >= right {
                break;
            }
            a.swap(left, right);
            left += 1;
            right -= 1;
        }
        if k < left {
            a = &mut a[..left];
        } else {
            k -= left;
            a = &mut a[left..];
        }
    }
    a.sort_by(|x, y| x.partial_cmp(y).unwrap());
    a[k]
}

fn adjust_heap(heap: &mut [f32], root: usize, item: f32) {
    let mut hole = root;
    while hole < heap.len() / 2 {
        let left = 2 * hole + 1;
        let child = if left + 1 == heap.len() || heap[left] > heap[left + 1] {
            left
        } else {
            left + 1
        };
        heap[hole] = heap[child];
        hole = child;
    }
    while hole > root {
        let parent = (hole - 1) / 2;
        if heap[parent] >= item {
            break;
        }
        heap[hole] = heap[parent];
        hole = parent;
    }
    heap[hole] = item;
}

fn text(value: &[u8]) -> Option<&[u8]> {
    match value {
        b"" | b"\x7f" | b"\0" | b"\x07" => None,
        _ => Some(value),
    }
}

// The release GenomicsDB writer emits IDs in libstdc++ unordered_set order.
// Match its 64-bit string bucket selection without linking another runtime.
fn id_hash(id: &[u8]) -> u64 {
    const M: u64 = 0xc6a4_a793_5bd1_e995;
    let mut hash = 0xc70f_6907 ^ (id.len() as u64).wrapping_mul(M);
    let mut words = id.chunks_exact(8);
    for word in &mut words {
        let x = u64::from_le_bytes(word.try_into().unwrap()).wrapping_mul(M);
        hash ^= (x ^ (x >> 47)).wrapping_mul(M);
        hash = hash.wrapping_mul(M);
    }
    if !words.remainder().is_empty() {
        let mut tail = [0; 8];
        tail[..words.remainder().len()].copy_from_slice(words.remainder());
        hash = (hash ^ u64::from_le_bytes(tail)).wrapping_mul(M);
    }
    hash = (hash ^ (hash >> 47)).wrapping_mul(M);
    hash ^ (hash >> 47)
}

fn order_id_fields(ids: &mut [&[u8]]) {
    // At each rehash the previous iteration order becomes the insertion order.
    // New buckets go to the front, as does each new entry within a bucket.
    const BUCKETS: &[usize] = &[
        13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229,
        172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689, 24607243,
        49969847, 101473717, 206062531, 418451333, 849749479, 1725587117, 3504151727,
    ];
    for &capacity in BUCKETS {
        let len = ids.len().min(capacity);
        let bucket = |id: &[u8]| id_hash(id) as usize % capacity;
        let mut first = vec![usize::MAX; capacity];
        for (i, id) in ids[..len].iter().enumerate() {
            let b = bucket(id);
            first[b] = first[b].min(i);
        }
        ids[..len].reverse();
        ids[..len].sort_by_cached_key(|id| std::cmp::Reverse(first[bucket(id)]));
        if len == ids.len() {
            break;
        }
    }
}

fn distinct_ids<'a>(mut parts: impl Iterator<Item = &'a [u8]>) -> std::borrow::Cow<'a, [u8]> {
    use std::borrow::Cow;
    let Some(first) = parts.next() else {
        return Cow::Borrowed(b".");
    };
    let Some(second) = parts.find(|&s| s != first) else {
        return Cow::Borrowed(if first.is_empty() { b"." } else { first });
    };
    // For two values the second precedes the first regardless of the bucket.
    let Some(third) = parts.find(|&s| s != first && s != second) else {
        return Cow::Owned([second, first].join(&b';'));
    };
    let mut ids = vec![first, second, third];
    let mut seen = std::collections::HashSet::from([first, second, third]);
    ids.extend(parts.filter(|&s| seen.insert(s)));
    order_id_fields(&mut ids);
    Cow::Owned(ids.join(&b';'))
}

fn merge_id_field(calls: &[Option<Call>]) -> std::borrow::Cow<'_, [u8]> {
    let ids = calls.iter().flatten().filter_map(|call| text(call.field(ID)));
    distinct_ids(ids.flat_map(|s| s.strip_suffix(b";").unwrap_or(s).split(|&c| c == b';')))
}

#[derive(Default)]
struct Info {
    medians: [Vec<f32>; MEDIANS.len()],
    raw: Option<[Option<i64>; 2]>,
    depth: i64,
    have_dp: bool,
}

impl Info {
    fn add(&mut self, call: &Call, pos: i64, reference_block: bool) -> io::Result<()> {
        // DP belongs to m_FORMAT_fields_vec, so handle_deletions invalidates
        // the combined INFO fields below but does not suppress this depth.
        if !reference_block {
            let dp = call.int(DP);
            let sample_dp = call.int(DP_FORMAT);
            self.have_dp |= dp.is_some() || sample_dp.is_some();
            self.depth += i64::from(dp.or_else(|| call.int(MIN_DP)).or(sample_dp).unwrap_or(0));
        }
        if spanning(call, pos) {
            return Ok(());
        }
        for ((id, _), values) in MEDIANS.iter().zip(&mut self.medians) {
            let bytes = call.field(*id);
            if bytes.is_empty() {
                continue;
            }
            let f = f32::from_le_bytes(
                bytes
                    .try_into()
                    .map_err(|_| invalid("Invalid INFO float"))?,
            );
            if f == f32::MAX || matches!(f.to_bits(), 0x7f800001 | 0x7f800002) {
                continue;
            }
            if f.is_nan() {
                return Err(io::Error::new(
                    ErrorKind::Unsupported,
                    "NaN in median INFO field",
                ));
            }
            values.push(f);
        }
        let mut ints = call.ints(RAW_MQ_AND_DP);
        if ints.len() != 0 {
            if ints.len() != 2 {
                return Err(invalid("Expected two RAW_MQandDP values"));
            }
            let pair = [ints.next().unwrap(), ints.next().unwrap()];
            if pair != [i32::MAX; 2] {
                let sums = self.raw.get_or_insert([None; 2]);
                for (sum, n) in sums.iter_mut().zip(pair) {
                    if n != MISSING && n != VECTOR_END {
                        *sum.get_or_insert(0) += i64::from(n);
                    }
                }
            }
        }
        Ok(())
    }

    fn handle_info_fields(
        &mut self,
        out: &mut Vec<u8>,
        pos: i64,
        end: i64,
        extra: &AdditionalInfo,
    ) -> io::Result<()> {
        let begin = out.len();
        let key = |out: &mut Vec<u8>, name: &[u8]| {
            if out.len() > begin {
                out.push(b';');
            }
            out.extend_from_slice(name);
        };
        if end > pos {
            key(out, b"END=");
            integer(out, end);
        }
        for ((field, name), values) in MEDIANS.iter().zip(&mut self.medians) {
            if *field == 14 {
                if let Some(pair) = self.raw {
                    key(out, b"RAW_MQandDP=");
                    for (i, v) in pair.into_iter().enumerate() {
                        if i > 0 {
                            out.push(b',');
                        }
                        if let Some(n) = v {
                            integer(out, n);
                        } else {
                            out.push(b'.');
                        }
                    }
                }
            }
            if !values.is_empty() {
                key(out, name);
                kputd(out, upper_median(values))?;
            }
        }
        for (name, value) in extra {
            key(out, name.as_bytes());
            out.push(b'=');
            match value {
                CombinedValue::Text(data) => out.extend_from_slice(data),
                CombinedValue::Floats(numbers) => {
                    for (i, n) in numbers.iter().enumerate() {
                        if i > 0 {
                            out.push(b',');
                        }
                        if let Some(n) = n {
                            kputd(out, *n)?;
                        } else {
                            out.push(b'.');
                        }
                    }
                }
                CombinedValue::Integers(numbers) => {
                    for (i, n) in numbers.iter().enumerate() {
                        if i > 0 {
                            out.push(b',');
                        }
                        if let Some(n) = n {
                            integer(out, *n);
                        } else {
                            out.push(b'.');
                        }
                    }
                }
            }
        }
        if self.have_dp && self.depth > 0 {
            key(out, b"DP=");
            integer(out, self.depth);
        }
        if out.len() == begin {
            out.push(b'.');
        }
        Ok(())
    }
}

fn write_gt(out: &mut Vec<u8>, gt: &[i32]) -> io::Result<()> {
    if gt.is_empty() {
        out.push(b'.');
        return Ok(());
    }
    if gt.len() % 2 == 0 {
        return Err(invalid("Expected interleaved GT alleles and phases"));
    }
    for i in (0..gt.len()).step_by(2) {
        if i != 0 {
            out.push(if gt[i - 1] == 0 { b'/' } else { b'|' });
        }
        if gt[i] < 0 {
            out.push(b'.');
        } else {
            integer(out, i64::from(gt[i]));
        }
    }
    Ok(())
}

fn write_integers(out: &mut Vec<u8>, values: impl Iterator<Item = i32>) {
    let start = out.len();
    for v in values.take_while(|&v| v != VECTOR_END) {
        if out.len() > start {
            out.push(b',');
        }
        if v == MISSING {
            out.push(b'.');
        } else {
            integer(out, i64::from(v));
        }
    }
    if out.len() == start {
        out.push(b'.');
    }
}

fn write_format_value(out: &mut Vec<u8>, column: &FormatColumn, row: usize) -> io::Result<()> {
    let values = column.row(row);
    if values.is_empty() {
        out.push(b'.');
        return Ok(());
    }
    match column.field.kind {
        FieldType::Int32 => write_integers(out, values.iter().copied()),
        FieldType::Float32 => {
            for (i, &value) in values.iter().enumerate() {
                if i != 0 {
                    out.push(b',');
                }
                if value == 0x7f80_0001 {
                    out.push(b'.');
                } else {
                    kputd(out, f32::from_bits(value as u32))?;
                }
            }
        }
        FieldType::Char => out.extend(values.iter().map(|&v| v as u8)),
        _ => return Err(invalid("Unsupported VCF FORMAT storage type")),
    }
    Ok(())
}

fn handle_format_fields(
    out: &mut Vec<u8>,
    calls: &[Option<Call>],
    merged: &Merged,
    present: &[bool; CORE_FIELDS],
) -> io::Result<()> {
    let mut core = [0usize; FORMAT.len()];
    let mut extended;
    let fields = if merged.formats.is_empty() {
        &mut core[..]
    } else {
        extended = vec![0usize; FORMAT.len() + merged.formats.len()];
        &mut extended[..]
    };
    let mut count = 0;
    // GT is first, shared DP is last. Merge the other fields by name,
    // omitting columns that are missing for every sample at this locus.
    let mut extra = merged.formats.iter().enumerate().filter(|(_, col)| col.width != 0).peekable();
    for (field, name) in FORMAT {
        while field != GT && extra.peek().is_some_and(|(_, col)| {
            field == DP_FORMAT || col.field.name.as_bytes() < name
        }) {
            let (index, col) = extra.next().unwrap();
            fields[count] = CORE_FIELDS + index;
            out.push(if count == 0 { b'\t' } else { b':' });
            out.extend_from_slice(col.field.name.as_bytes());
            count += 1;
        }
        if present[field] {
            fields[count] = field;
            out.push(if count == 0 { b'\t' } else { b':' });
            out.extend_from_slice(name);
            count += 1;
        }
    }
    if count == 0 {
        out.extend_from_slice(b"\t.");
    }
    for (row, (call, sample)) in calls.iter().zip(&merged.samples).enumerate() {
        out.push(b'\t');
        if count == 0 {
            out.push(b'.');
            continue;
        }
        for (i, &field) in fields[..count].iter().enumerate() {
            if i > 0 {
                out.push(b':');
            }
            let Some(call) = call else {
                out.push(b'.');
                continue;
            };
            match field {
                n if n >= CORE_FIELDS => write_format_value(out, &merged.formats[n - CORE_FIELDS], row)?,
                GT => write_gt(out, &sample.gt)?,
                AD => write_integers(out, sample.ad.iter().copied()),
                PL => write_integers(out, sample.pl.iter().copied()),
                PGT | PID => out.extend_from_slice(text(call.field(field)).unwrap_or(b".")),
                SB if call.ints(SB).any(|v| v != i32::MAX) => write_integers(out, call.ints(SB)),
                SB => out.push(b'.'),
                _ => match call.int(field) {
                    Some(n) => integer(out, i64::from(n)),
                    None => out.push(b'.'),
                },
            }
        }
    }
    Ok(())
}

/// Append one VCF record with one-based inclusive coordinates. Leave the
/// existing output unmodified if a field cannot be represented exactly.
pub fn write_record(
    out: &mut Vec<u8>,
    contig: &str,
    pos: i64,
    end: i64,
    calls: &[Option<Call>],
    merged: &Merged,
) -> io::Result<()> {
    write_record_with_info_depth(out, contig, pos, end, calls, merged, true)
}

/// HTSlib cannot add INFO/DP when the template declares DP only in FORMAT.
/// Keep the stored known DP field and its reduction, but mirror that header
/// constraint in text output, as BcfWriter already does via keys[DP].
pub(crate) fn write_record_with_info_depth(
    out: &mut Vec<u8>,
    contig: &str,
    pos: i64,
    end: i64,
    calls: &[Option<Call>],
    merged: &Merged,
    info_depth_declared: bool,
) -> io::Result<()> {
    if calls.len() != merged.samples.len() || calls.is_empty() || pos < 1 || end < pos {
        return Err(invalid("Invalid combined gVCF position or sample count"));
    }
    let reference_block = merged.reference.len() == 1
        && merged.alternates.len() == 1
        && merged.alternates[0] == b"<NON_REF>";
    let mut info = Info::default();
    let mut present = [false; CORE_FIELDS];
    for (call, sample) in calls.iter().zip(&merged.samples) {
        let Some(call) = call else { continue };
        info.add(call, pos, reference_block)?;
        present[GT] |= !sample.gt.is_empty();
        present[AD] |= !sample.ad.is_empty();
        present[PL] |= !sample.pl.is_empty();
        for id in [GQ, MIN_DP, PS, DP_FORMAT] {
            if !present[id] {
                present[id] = call.int(id).is_some();
            }
        }
        for id in [PGT, PID] {
            if !present[id] {
                present[id] = text(call.field(id)).is_some();
            }
        }
        if !present[SB] {
            present[SB] = call.ints(SB).any(|v| v != i32::MAX);
        }
    }
    info.have_dp &= info_depth_declared;
    let id = merge_id_field(calls);
    let start = out.len();
    out.extend_from_slice(contig.as_bytes());
    out.push(b'\t');
    integer(out, pos);
    out.push(b'\t');
    out.extend_from_slice(&id);
    out.push(b'\t');
    out.extend_from_slice(&merged.reference);
    out.push(b'\t');
    if merged.alternates.is_empty() {
        out.push(b'.');
    }
    for (i, alt) in merged.alternates.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        out.extend_from_slice(alt);
    }
    out.extend_from_slice(b"\t.\t.\t");
    if let Err(error) = info
        .handle_info_fields(out, pos, end, &merged.additional_info)
        .and_then(|()| handle_format_fields(out, calls, merged, &present))
    {
        out.truncate(start);
        return Err(error);
    }
    out.push(b'\n');
    Ok(())
}
