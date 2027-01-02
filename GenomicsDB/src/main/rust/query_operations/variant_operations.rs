//! GenomicsDB 1.5.5 VariantOperations and the germline subset of
//! BroadCombinedGVCFOperator::handle_deletions. Calls are in TileDB row order.
use super::variant_field_handler::{AdditionalInfo, CombinedInfo};
use crate::genomicsdb::query_variants::Call;
use crate::genomicsdb::{
    variant_array_schema::FieldType,
    vid_mapper::{Cardinality, FormatField, InfoField},
};
use std::io::{self, ErrorKind};

const REF: usize = 1;
const ALT: usize = 2;
const AD: usize = 15;
const GQ: usize = 17;
const GT: usize = 18;
const PL: usize = 22;
const NON_REF: &[u8] = b"<NON_REF>";
const MISSING: i32 = i32::MIN;

#[derive(Default)]
pub struct Sample {
    /// Alternating allele and phase entries. A no-call allele is -1.
    pub gt: Vec<i32>,
    pub ad: Vec<i32>,
    pub pl: Vec<i32>,
}

#[derive(Default)]
pub struct Merged {
    pub(crate) additional_info: AdditionalInfo,
    pub(crate) formats: Vec<FormatColumn>,
    pub reference: Vec<u8>,
    pub alternates: Vec<Vec<u8>>,
    pub samples: Vec<Sample>,
}

// One reusable set of buffers per query. Keep IEEE-754 words intact until
// serialization, including negative zero and the BCF missing sentinel.
pub(crate) struct FormatColumn {
    pub field: FormatField,
    pub width: usize,
    data: Vec<i32>,
    ends: Vec<usize>,
}

impl FormatColumn {
    pub fn row(&self, row: usize) -> &[i32] {
        &self.data[self.ends[row]..self.ends[row + 1]]
    }

    fn append(
        &mut self,
        call: &Call,
        reverse: Option<&[usize]>,
        ploidy: usize,
        include_genotypes: bool,
        max_genotypes: usize,
    ) -> io::Result<()> {
        let spec = &self.field;
        let raw = call.field(spec.slot);
        if raw.is_empty() || (spec.cardinality == Cardinality::Genotype && !include_genotypes) {
            return Ok(());
        }
        if spec.kind == FieldType::Char {
            self.data.extend(raw.iter().copied().map(i32::from));
            return Ok(());
        }
        if raw.len() % 4 != 0 || spec.width.is_some_and(|w| w != raw.len() / 4) {
            return Err(invalid("Invalid GenomicsDB FORMAT vector size"));
        }
        let (null, missing) = match spec.kind {
            FieldType::Float32 => (f32::MAX.to_bits() as i32, 0x7f80_0001),
            FieldType::Int32 => (i32::MAX, MISSING),
            _ => return Err(invalid("Unsupported GenomicsDB FORMAT vector type")),
        };
        if call.ints(spec.slot).all(|v| v == null) {
            return Ok(());
        }
        match (spec.cardinality, reverse) {
            (Cardinality::Genotype, Some(map)) => {
                remap_data_based_on_genotype(raw, map, ploidy, max_genotypes, missing, &mut self.data);
            }
            (Cardinality::Allele | Cardinality::Alternate, Some(map)) => {
                let offset = usize::from(spec.cardinality == Cardinality::Alternate);
                for &src in &map[offset..] {
                    let word = src.checked_sub(offset).and_then(|n| element(raw, n));
                    self.data.push(word.unwrap_or(missing));
                }
            }
            _ => self.data.extend(call.ints(spec.slot)),
        }
        Ok(())
    }
}

// One workspace per active scan. The borrowed result is valid through the
// synchronous VCF or BCF writer call. There are no pointers into prior calls.
#[derive(Default)]
pub(crate) struct MergeScratch {
    merged: Merged,
    forward: Vec<usize>,
    ends: Vec<usize>,
    reverse: Vec<usize>,
    non_ref: Option<Vec<u8>>,
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn alts(call: &Call) -> impl Iterator<Item = &[u8]> {
    call.field(ALT).split(|&b| b == b'|')
}

fn non_ref(alt: &[u8]) -> bool {
    alt.starts_with(b"&")
}

/// REF and ALT projection of the active calls. No genotype or annotation
/// fields are available to a site-only consumer.
pub struct Site<'a> {
    pub(crate) calls: &'a [Option<Call>],
    pub start: i64,
    pub end: i64,
}

impl Site<'_> {
    /// merge_alt_alleles retains NON_REF even when reducing a spanning deletion.
    pub fn includes_non_ref(&self) -> bool {
        self.calls
            .iter()
            .flatten()
            .any(|call| alts(call).any(non_ref))
    }

    /// Project the allele lengths and merged ALTs with the ordinary allele
    /// map. A missing reference base is represented by N, of length one.
    /// For a spanning deletion the selected allele always maps to '*'.
    /// Likelihoods select its sample index, which is not part of this result.
    pub fn merged_alternates(&self) -> io::Result<(usize, Vec<Vec<u8>>)> {
        let mut reference = Vec::new();
        merge_reference_allele(self.calls, self.start, &mut reference)?;
        let mut alternates = Vec::new();
        let mut forward = Vec::new();
        let mut has_non_ref = false;
        for call in self.calls.iter().flatten() {
            forward.clear();
            has_non_ref |=
                merge_alt_alleles(call, self.start, &reference, &mut alternates, &mut forward)?;
        }
        if has_non_ref {
            alternates.push(NON_REF.to_vec());
        }
        if alternates.is_empty() {
            return Err(invalid("Invalid number of GenomicsDB alternate alleles"));
        }
        Ok((reference.len(), alternates))
    }
}

fn is_symbolic_allele(alt: &[u8]) -> bool {
    non_ref(alt)
        || alt == b"*"
        || (alt.starts_with(b"<") && alt.ends_with(b">"))
        || alt.contains(&b'[')
        || alt.contains(&b']')
}

// VariantUtils::is_deletion_or_MNV in vcf/known_field_info.h. An equal
// length replacement with a single mismatching base is not an MNV.
fn is_deletion_or_mnv(reference: &[u8], alt: &[u8]) -> bool {
    if reference.len() <= 1 {
        return false;
    }
    if is_symbolic_allele(alt) {
        return alt == b"*";
    }
    alt.len() < reference.len()
        || (alt.len() == reference.len()
            && reference
                .iter()
                .zip(alt)
                .filter(|(a, b)| a != b)
                .nth(1)
                .is_some())
}

pub fn contains_deletion_or_mnv(call: &Call) -> bool {
    let reference = call.field(REF);
    reference.len() > 1 && alts(call).any(|alt| is_deletion_or_mnv(reference, alt))
}

/// The scanner supplies only active calls. The same condition also
/// invalidates combined INFO fields on the interior of a deletion or MNV.
pub fn spanning(call: &Call, pos: i64) -> bool {
    call.start < pos && contains_deletion_or_mnv(call)
}

fn merge_reference_allele(calls: &[Option<Call>], pos: i64, merged: &mut Vec<u8>) -> io::Result<()> {
    merged.clear();
    merged.push(b'N');
    for call in calls.iter().flatten() {
        let reference = call.field(REF);
        if reference.is_empty() {
            return Err(invalid("Missing GenomicsDB reference allele"));
        }
        if call.start < pos {
            continue;
        }
        let len = merged.len();
        if merged[0] == b'N' && (reference.len() > len || reference[0] != b'N') {
            merged.clear();
            merged.extend_from_slice(reference);
        } else if reference.len() > len {
            merged.extend_from_slice(&reference[len..]);
        }
    }
    Ok(())
}

// Variable-length integer fields are invalid if every element is a
// TileDB null. BCF missing elements inside a vector are retained.
fn vector(call: &Call, id: usize) -> io::Result<&[u8]> {
    let bytes = call.field(id);
    if bytes.len() % 4 != 0 {
        return Err(invalid("Incomplete GenomicsDB FORMAT integer"));
    }
    if !bytes.is_empty() && call.ints(id).any(|n| n != i32::MAX) {
        Ok(bytes)
    } else {
        Ok(&[])
    }
}

fn element(bytes: &[u8], index: usize) -> Option<i32> {
    let start = index.checked_mul(4)?;
    let raw = bytes.get(start..)?.get(..4)?;
    Some(i32::from_le_bytes(raw.try_into().unwrap()))
}

// Return None on overflow. The caller can then omit an oversized Number=G
// field, or report a missing value for a truncated input likelihood vector.
fn choose(n: usize, k: usize) -> Option<usize> {
    if k > n {
        return Some(0);
    }
    let mut value = 1usize;
    for i in 1..=k.min(n - k) {
        let next = (value as u128) * ((n - i + 1) as u128) / (i as u128);
        value = usize::try_from(next).ok()?;
    }
    Some(value)
}

fn genotype_count(alt_count: usize, ploidy: usize) -> Option<usize> {
    let n = alt_count.checked_add(ploidy)?;
    match ploidy {
        1 => Some(n),
        2 => n.checked_mul(n - 1).map(|v| v / 2),
        _ => choose(n, ploidy),
    }
}

/// Select the first deletion in case of ties or absent likelihoods. The
/// homozygous genotype for allele i is last among genotypes over 0..=i.
fn handle_deletions(call: &Call) -> io::Result<usize> {
    let ploidy = (vector(call, GT)?.len() / 4).div_ceil(2);
    let pl = vector(call, PL)?;
    let mut selected = None;
    let mut minimum = i32::MAX;
    for (i, alt) in alts(call).enumerate() {
        if is_deletion_or_mnv(call.field(REF), alt) {
            selected.get_or_insert(i + 1);
            if let Some(value) = genotype_count(i + 1, ploidy)
                .and_then(|n| element(pl, n - 1))
                .filter(|&v| v < minimum)
            {
                minimum = value;
                selected = Some(i + 1);
            }
        }
    }
    selected.ok_or_else(|| invalid("Missing spanning deletion allele"))
}

// Two special values for a forward map. The final NON_REF index is only
// known after visiting every sample. Dropped deletion alleles have no
// reverse mapping, even when their GT is represented by NON_REF.
const LAST: usize = usize::MAX;
pub(super) const UNMAPPED: usize = usize::MAX - 1;

fn intern(merged: &mut Vec<Vec<u8>>, alt: &[u8], suffix: &[u8]) -> usize {
    if let Some(i) = merged.iter().position(|s| {
        s.len() == alt.len() + suffix.len() && s.starts_with(alt) && s.ends_with(suffix)
    }) {
        return i + 1;
    }
    let mut value = Vec::with_capacity(alt.len() + suffix.len());
    value.extend_from_slice(alt);
    value.extend_from_slice(suffix);
    merged.push(value);
    merged.len()
}

/// Append one input-to-merged map. Compose the deletion reduction and the
/// final allele map without modifying the scanner's live, reusable call.
fn merge_alt_alleles(
    call: &Call,
    pos: i64,
    reference: &[u8],
    merged: &mut Vec<Vec<u8>>,
    forward: &mut Vec<usize>,
) -> io::Result<bool> {
    let deletion = if spanning(call, pos) && !matches!(call.field(ALT), b"*" | b"*|&") {
        Some(handle_deletions(call)?)
    } else {
        None
    };
    let suffix = reference.get(call.field(REF).len()..).unwrap_or_default();
    let mut has_non_ref = false;
    forward.push(0);
    for (i, alt) in alts(call).enumerate() {
        if alt.is_empty() {
            return Err(invalid("Empty GenomicsDB alternate allele"));
        }
        let target = if non_ref(alt) {
            has_non_ref = true;
            LAST
        } else if let Some(chosen) = deletion {
            if i + 1 == chosen {
                intern(merged, b"*", &[])
            } else {
                UNMAPPED
            }
        } else {
            let extra = if is_symbolic_allele(alt) {
                &[][..]
            } else {
                suffix
            };
            intern(merged, alt, extra)
        };
        forward.push(target);
    }
    Ok(has_non_ref)
}

fn remap_gt_field(
    gt: &mut [i32],
    forward: &[usize],
    last_alt: usize,
    has_non_ref: bool,
) -> io::Result<()> {
    if !gt.is_empty() && gt.len() % 2 == 0 {
        return Err(invalid("Expected interleaved GT alleles and phase flags"));
    }
    for (i, value) in gt.iter_mut().enumerate() {
        if i % 2 != 0 {
            if !matches!(*value, 0 | 1) {
                return Err(invalid("Invalid GenomicsDB GT phase flag"));
            }
            continue;
        }
        if matches!(*value, -1 | MISSING | i32::MAX) {
            *value = -1;
            continue;
        }
        let target = forward
            .get(*value as usize)
            .ok_or_else(|| invalid("Invalid GT allele"))?;
        *value = match *target {
            UNMAPPED if !has_non_ref => -1,
            UNMAPPED | LAST => last_alt as i32,
            n => n as i32,
        };
    }
    Ok(())
}

fn remap_data_based_on_genotype(
    pl: &[u8],
    reverse: &[usize],
    ploidy: usize,
    max_genotypes: usize,
    missing: i32,
    out: &mut Vec<i32>,
) {
    let Some(count) = genotype_count(reverse.len() - 1, ploidy).filter(|&n| n <= max_genotypes)
    else {
        return;
    };
    out.reserve(count);
    match ploidy {
        // The upstream zero-ploidy remapper leaves the resized copy intact.
        0 => out.push(element(pl, 0).unwrap_or(missing)),
        1 => {
            for &index in reverse {
                out.push(element(pl, index).unwrap_or(missing));
            }
        }
        2 => {
            for (j, &a) in reverse.iter().enumerate() {
                for &b in &reverse[..=j] {
                    let hi = a.max(b);
                    let index = hi
                        .checked_add(1)
                        .and_then(|n| hi.checked_mul(n))
                        .and_then(|n| (n / 2).checked_add(a.min(b)));
                    out.push(index.and_then(|k| element(pl, k)).unwrap_or(missing));
                }
            }
        }
        _ => {
            // VCF genotype order is colexicographic on sorted allele tuples.
            let mut gt = vec![0usize; ploidy];
            let mut source = Vec::with_capacity(ploidy);
            for _ in 0..count {
                source.clear();
                source.extend(gt.iter().map(|&i| reverse[i]));
                source.sort_unstable();
                let index = source.iter().enumerate().try_fold(0usize, |sum, (i, &a)| {
                    sum.checked_add(choose(a.checked_add(i)?, i + 1)?)
                });
                out.push(index.and_then(|k| element(pl, k)).unwrap_or(missing));
                let mut i = 0;
                while i + 1 < ploidy && gt[i] == gt[i + 1] {
                    i += 1;
                }
                gt[i] += 1;
                gt[..i].fill(0);
            }
        }
    }
}

pub fn merge(
    calls: &[Option<Call>],
    pos: i64,
    base: impl FnOnce() -> io::Result<u8>,
    max_alt: usize,
    max_genotypes: usize,
) -> io::Result<Merged> {
    let mut scratch = MergeScratch::default();
    merge_with_fields(calls, pos, base, max_alt, max_genotypes, &[], &[], &mut scratch)?;
    Ok(scratch.merged)
}

pub(crate) fn merge_with_fields<'a>(
    calls: &[Option<Call>],
    pos: i64,
    base: impl FnOnce() -> io::Result<u8>,
    max_alt: usize,
    max_genotypes: usize,
    extra: &[InfoField],
    format_extra: &[FormatField],
    scratch: &'a mut MergeScratch,
) -> io::Result<&'a mut Merged> {
    let MergeScratch { merged, forward, ends, reverse, non_ref } = scratch;
    let Merged { reference, alternates, samples, additional_info, formats } = merged;
    // Scratch and schema both live for the duration of a single scan.
    if formats.is_empty() && !format_extra.is_empty() {
        formats.extend(format_extra.iter().map(|field| FormatColumn {
            field: field.clone(),
            width: 0,
            data: Vec::new(),
            ends: Vec::with_capacity(calls.len() + 1),
        }));
        formats.sort_by(|a, b| a.field.name.cmp(&b.field.name));
    }
    for col in formats.iter_mut() {
        col.width = 0;
        col.data.clear();
        col.ends.clear();
        col.ends.push(0);
    }
    merge_reference_allele(calls, pos, reference)?;
    if alternates.last().is_some_and(|a| a.as_slice() == NON_REF) {
        *non_ref = alternates.pop();
    }
    alternates.clear();
    let mut has_non_ref = false;
    forward.clear();
    forward.reserve(calls.len().saturating_mul(2));
    ends.clear();
    ends.reserve(calls.len());
    for call in calls {
        if let Some(call) = call {
            has_non_ref |= merge_alt_alleles(call, pos, reference, alternates, forward)?;
        }
        ends.push(forward.len());
    }
    if has_non_ref {
        alternates.push(non_ref.take().unwrap_or_else(|| NON_REF.to_vec()));
    }
    let last = alternates.len();
    if last > i32::MAX as usize || last == 0 {
        return Err(invalid("Invalid number of GenomicsDB alternate alleles"));
    }
    let reference_block = reference.len() == 1 && last == 1 && has_non_ref;
    if reference.as_slice() == b"N" {
        let base = base()?.to_ascii_uppercase();
        if matches!(base, b'A' | b'C' | b'G' | b'T') {
            reference[0] = base;
        }
    }
    samples.resize_with(calls.len(), Sample::default);
    reverse.resize(last + 1, UNMAPPED);
    let mut combined = CombinedInfo::new(extra);
    let mut start = 0;
    for ((call, &end), sample) in calls.iter().zip(ends.iter()).zip(samples.iter_mut()) {
        let map = &forward[start..end];
        start = end;
        // A missing call or suppressed PL must not inherit any previous
        // field. Keep the allocations, including for a row absent here.
        sample.gt.clear();
        sample.ad.clear();
        sample.pl.clear();
        let Some(call) = call else {
            for col in formats.iter_mut() {
                col.ends.push(col.data.len());
            }
            continue;
        };
        let gt = vector(call, GT)?;
        let ad = vector(call, AD)?;
        let pl = vector(call, PL)?;
        let fallback = map.iter().rposition(|&n| n == LAST);
        if !gt.is_empty() {
            sample.gt.extend(call.ints(GT));
            remap_gt_field(&mut sample.gt, map, last, fallback.is_some())?;
        }
        // The same LUT remaps AD, PL and multi-dimensional Number=R
        // annotations. Fill a fallback only when an input lacks a given ALT.
        let have_info = !extra.is_empty() && !spanning(call, pos);
        if have_info || (!reference_block && (!ad.is_empty() || !pl.is_empty() || !formats.is_empty())) {
            reverse.fill(UNMAPPED);
            for (source, &target) in map.iter().enumerate() {
                match target {
                    UNMAPPED => {}
                    LAST => reverse[last] = source,
                    n => reverse[n] = source,
                }
            }
            if have_info {
                combined.add(call, reverse, fallback)?;
            }
            if let Some(source) = fallback {
                for index in reverse.iter_mut() {
                    if *index == UNMAPPED {
                        *index = source;
                    }
                }
            }
        }
        if reference_block {
            // GA4GHOperator skips Number=R/G remapping for pure reference blocks.
            if !ad.is_empty() {
                sample.ad.extend(call.ints(AD));
            }
            if !pl.is_empty() && last <= max_alt {
                sample.pl.extend(call.ints(PL));
            }
        } else if !ad.is_empty() || !pl.is_empty() {
            if !ad.is_empty() {
                sample
                    .ad
                    .extend(reverse.iter().map(|&i| element(ad, i).unwrap_or(MISSING)));
            }
            if !pl.is_empty() && last <= max_alt {
                remap_data_based_on_genotype(
                    pl,
                    reverse,
                    sample.gt.len().div_ceil(2),
                    max_genotypes,
                    MISSING,
                    &mut sample.pl,
                );
            }
        }
        for col in formats.iter_mut() {
            let start = col.data.len();
            col.append(
                call,
                (!reference_block).then_some(reverse.as_slice()),
                sample.gt.len().div_ceil(2),
                last <= max_alt,
                max_genotypes,
            )?;
            col.width = col.width.max(col.data.len() - start);
            col.ends.push(col.data.len());
        }
        // BroadCombinedGVCFOperator::handle_FORMAT_fields resets GT after
        // remapping. Missing or suppressed PL must not trigger this rule.
        if sample.pl.first() == Some(&0) && call.int(GQ) == Some(0) {
            for (i, allele) in sample.gt.iter_mut().enumerate() {
                *allele = if i % 2 == 0 { -1 } else { 0 };
            }
        }
    }
    *additional_info = combined.finish();
    Ok(merged)
}
