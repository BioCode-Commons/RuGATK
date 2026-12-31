//! Read group parameters for the flow quality walkers. The Java cache is
//! indexed by read group name. Keep the cache scoped to the active traversal.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::collections::HashMap;

pub(crate) struct ReadGroupInfo {
    pub flowOrder: String,
    pub maxClass: usize,
    pub mods: Vec<(usize, i32)>,
}

fn parseNumber(raw: &str) -> HtsResult<i32> {
    parseInt(&JStr::from(raw)).map_err(|_| {
        exception(
            "java.lang.NumberFormatException",
            format!("For input string: \"{raw}\""),
        )
    })
}

fn getFlowMatrixModsInstructions(mods: Option<&str>, max: usize) -> HtsResult<Vec<(usize, i32)>> {
    let Some(mods) = mods else {
        return Ok(Vec::new());
    };
    let mut by_len = vec![0; max + 1];
    let mut values = mods.trim_end_matches(',').split(',');
    while let (Some(src), Some(dest)) = (values.next(), values.next()) {
        let src = parseNumber(src)?;
        if src < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("the index cannot be negative: {src}"),
            ));
        }
        if src as usize > max {
            return Err(exception("java.lang.IllegalArgumentException",format!("the index points past the last element of the collection or array: {src} > {max}")));
        }
        by_len[src as usize] = parseNumber(dest)?;
    }
    Ok(by_len
        .into_iter()
        .enumerate()
        .filter(|(_, v)| *v != 0)
        .collect())
}
pub(crate) fn getReadGroupInfo<'a>(
    cache: &'a mut HashMap<String, ReadGroupInfo>,
    read: &SAMRecord,
    mods: Option<&str>,
) -> HtsResult<&'a ReadGroupInfo> {
    if read
        .getAttribute("tp")
        .map_err(|e| exception(e.className(), e))?
        .is_none()
    {
        for tag in ["kr", "ti"] {
            if read
                .getAttribute(tag)
                .map_err(|e| exception(e.className(), e))?
                .is_some()
            {
                return Err(exception(
                    "java.lang.UnsupportedOperationException",
                    format!("legacy flow matrix tag {tag}"),
                ));
            }
        }
        let name = read.getReadName().unwrap_or("null");
        let desc = if !mapped(read) || read.getCigar().map_err(sam_error)?.isEmpty() {
            format!("{name} UNMAPPED")
        } else {
            format!(
                "{name} {}:{}-{}",
                read.getReferenceName(),
                read.getAlignmentStart(),
                read.getAlignmentEnd().map_err(sam_error)?
            )
        };
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("read must be flow based: {desc}"),
        ));
    }
    let rg = read.getReadGroup().map_err(sam_error)?.ok_or_else(|| {
        exception(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.",
        )
    })?;
    let name = rg.getReadGroupId().unwrap_or_default();
    if !cache.contains_key(name) {
        let flowOrder = rg.getFlowOrder().ok_or_else(|| {
            exception(
                "java.lang.RuntimeException",
                format!("Malformed Ultima read group identified, aborting: {name}"),
            )
        })?;
        let max = rg
            .getAttribute("mc")
            .map(parseNumber)
            .transpose()?
            .unwrap_or(12);
        if !(1..=65535).contains(&max) || flowOrder.is_empty() || !flowOrder.is_ascii() {
            return Err(exception(
                "java.lang.UnsupportedOperationException",
                "unsupported flow read group configuration",
            ));
        }
        let maxClass = max as usize;
        let mods = getFlowMatrixModsInstructions(mods, maxClass)?;
        cache.insert(
            name.to_owned(),
            ReadGroupInfo {
                flowOrder: flowOrder.to_owned(),
                maxClass,
                mods,
            },
        );
    }
    Ok(&cache[name])
}

pub(crate) fn calcFlowOrderLength(order: &str) -> usize {
    let first = order.as_bytes()[0];
    order.as_bytes()[1..]
        .iter()
        .position(|b| *b == first)
        .map(|i| i + 1)
        .unwrap_or(order.len())
}

#[derive(Clone, Copy, PartialOrd, Ord, PartialEq, Eq)]
pub(crate) enum CycleSkipStatus {
    NS,
    PCS,
    CS,
}
impl CycleSkipStatus {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::NS => "NS",
            Self::PCS => "PCS",
            Self::CS => "CS",
        }
    }
}

pub(crate) fn getCycleSkipStatus(
    read: &SAMRecord,
    reference: &[u8],
    order: &str,
) -> HtsResult<CycleSkipStatus> {
    use crate::{flow_based_key_codec::baseArrayToKey, queryname_sam::sam_error};
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let bases = read.getReadBases().unwrap_or_default();
    let mut status = CycleSkipStatus::NS;
    let (mut i, mut j) = (0, 0);
    for c in read.getCigar().map_err(sam_error)?.getCigarElements() {
        let n = c.getLength() as usize;
        let op = c.getOperator();
        if op == CigarOperator::M {
            let a = &bases[i.min(bases.len())..(i + n).min(bases.len())];
            let b = &reference[j.min(reference.len())..(j + n).min(reference.len())];
            if a != b {
                let alt = baseArrayToKey(a, order)?;
                let truth = baseArrayToKey(b, order)?;
                if alt.len() != truth.len() {
                    return Ok(CycleSkipStatus::CS);
                }
                if alt.iter().zip(truth).any(|(&x, y)| (x == 0) ^ (y == 0)) {
                    status = CycleSkipStatus::PCS;
                }
            }
        }
        if op.consumesReadBases() {
            i += n
        }
        if op.consumesReferenceBases() {
            j += n
        }
    }
    Ok(status)
}

use crate::mark_duplicates_spark_arguments::FlowArguments;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMTag};

pub(crate) const FLOW_BASED_INSIGNIFICANT_END: i32 = 0;

pub(crate) fn readEndMarkedUncertain(tm: &str) -> bool {
    tm.contains(['Q', 'Z'])
}
pub(crate) fn readEndMarkedUnclipped(tm: &str, qKnown: bool) -> bool {
    tm.contains('A') || (qKnown && tm.contains('Q'))
}
pub(crate) fn hasFlowTags(read: &SAMRecord) -> HtsResult<bool> {
    for tag in ["tp", "kr", "ti"] {
        if read
            .hasAttribute(tag)
            .map_err(|e| exception(e.className(), e))?
        {
            return Ok(true);
        }
    }
    Ok(false)
}
fn getReadFlowOrder<'a>(
    header: &'a SAMFileHeader,
    read: &SAMRecord,
) -> HtsResult<Option<&'a [u8]>> {
    let id = read
        .getStringAttribute(SAMTag::RG)
        .map_err(|e| exception(e.className(), e))?;
    Ok(id
        .and_then(|key| header.getReadGroup(key))
        .and_then(|rg| rg.getFlowOrder())
        .or_else(|| {
            header
                .getReadGroups()
                .iter()
                .find_map(|rg| rg.getFlowOrder())
        })
        .map(str::as_bytes))
}

pub(crate) fn flowSumOfBaseQualities(read: &SAMRecord) -> HtsResult<i32> {
    flowSumInRange(read, 0, read.getReadBases().unwrap_or_default().len())
}

// The first base of each run inside the scored interval supplies its quality.
pub(crate) fn flowSumInRange(read: &SAMRecord, begin: usize, end: usize) -> HtsResult<i32> {
    let bases = read.getReadBases().unwrap_or_default();
    let quals = read.getBaseQualities().unwrap_or_default();
    let mut last = 0u8;
    let mut quality = 0i8;
    let mut sum = 0i32;
    for i in begin..end {
        if bases[i] != last {
            quality = *quals.get(i).ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {i} out of bounds for length {}", quals.len()),
                )
            })? as i8;
            last = bases[i];
        }
        if quality >= 15 {
            sum = sum.wrapping_add(i32::from(quality));
        }
    }
    Ok(sum)
}

fn skipFlows<const REVERSE: bool>(
    bases: &[u8],
    order: Option<&[u8]>,
    mut remaining: i32,
) -> HtsResult<i32> {
    if bases.is_empty() || order == Some(&[]) {
        return Err(exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            "Empty read or flow order",
        ));
    }
    let base = |i: usize| {
        if REVERSE {
            bases[bases.len() - 1 - i]
        } else {
            bases[i]
        }
    };
    let mut offset = 0;
    let mut last = base(0);
    for i in 0..bases.len() {
        let current = base(i);
        if i != 0 {
            if current == last {
                continue;
            }
            remaining = remaining.wrapping_sub(1);
            if remaining <= 0 {
                return Ok(i as i32);
            }
        }
        if let Some(cycle) = order {
            if i != 0 {
                offset = (offset + 1) % cycle.len();
            }
            let initial = offset;
            while cycle[offset] != current {
                offset = (offset + 1) % cycle.len();
                remaining = remaining.wrapping_sub(1);
                if offset == initial {
                    // Do not spin forever when a read contains a base absent from FO.
                    return Err(crate::failure::Failure(
                        69,
                        "Read base absent from flow order".into(),
                    ));
                }
            }
            // GATK always consumes the first homopolymer, including when
            // the leading empty flows have already exhausted the budget.
            if i != 0 && remaining <= 0 {
                return Ok(i as i32);
            }
        }
        last = current;
    }
    Ok(bases.len() as i32)
}

pub(crate) fn getStrandedUnclippedStartForFlow(
    read: &SAMRecord,
    header: &SAMFileHeader,
    args: &FlowArguments,
    tm: &str,
    unclipped: i32,
    reverse: bool,
) -> HtsResult<i32> {
    let mut start = unclipped;
    if args.skip != 0 {
        let order = getReadFlowOrder(header, read)?;
        let bases = read.getReadBases().unwrap_or_default();
        start = if reverse {
            unclipped.wrapping_sub(skipFlows::<true>(bases, order, args.skip)?)
        } else {
            unclipped.wrapping_add(skipFlows::<false>(bases, order, args.skip)?)
        };
    } else if readEndMarkedUnclipped(tm, args.qKnown) {
        return Ok(start);
    }
    if !args.clipped {
        return Ok(start);
    }
    if reverse {
        Ok(start.min(read.getAlignmentEnd().map_err(sam_error)?))
    } else {
        Ok(start.max(read.getAlignmentStart()))
    }
}

pub(crate) fn getStrandedUnclippedEndForFlow(
    read: &SAMRecord,
    args: &FlowArguments,
    tm: &str,
    unclipped: i32,
    reverse: bool,
) -> HtsResult<i32> {
    if readEndMarkedUnclipped(tm, args.qKnown) {
        Ok(unclipped)
    } else if readEndMarkedUncertain(tm) {
        Ok(FLOW_BASED_INSIGNIFICANT_END)
    } else if !args.clipped {
        Ok(unclipped)
    } else if reverse {
        Ok(read.getAlignmentStart())
    } else {
        read.getAlignmentEnd().map_err(sam_error)
    }
}

/// Choose the maximum homopolymer class across flow read groups.
pub(crate) fn determineFlowAssemblyCollapseHmer(
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
) -> HtsResult<usize> {
    use crate::ngs_platform::NGSPlatform;
    let mut threshold = 0;
    for rg in header.getReadGroups().iter() {
        match NGSPlatform::fromReadGroupPL(rg.getPlatform()) {
            NGSPlatform::ULTIMA if rg.getFlowOrder().is_none() => {
                return Err(exception(
                    "java.lang.RuntimeException",
                    format!(
                        "Malformed Ultima read group identified, aborting: {}",
                        rg.getReadGroupId().unwrap_or_default()
                    ),
                ))
            }
            NGSPlatform::ULTIMA | NGSPlatform::LS454 => {
                let mc = rg
                    .getAttribute("mc")
                    .map(parseNumber)
                    .transpose()?
                    .unwrap_or(12);
                threshold = threshold.max(mc);
            }
            _ => {}
        }
    }
    Ok(threshold as usize)
}
