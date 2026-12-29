//! The GATK flow-space encoder used by the germline flow annotations.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub fn baseArrayToKey(bases: &[u8], flowOrder: &str) -> HtsResult<Vec<i32>> {
    baseArrayToKeyBytes(bases, flowOrder, flowOrder.as_bytes())
}

pub(crate) fn baseArrayToKeyBytes(
    bases: &[u8],
    flowOrder: &str,
    order: &[u8],
) -> HtsResult<Vec<i32>> {
    if order.is_empty() && !bases.is_empty() {
        return Err(Failure(
            3,
            "java.lang.ArithmeticException: / by zero".into(),
        ));
    }
    let mut result = Vec::new();
    let mut loc = 0;
    let mut periodGuard = 0;
    while loc < bases.len() {
        let flowBase = order[result.len() % order.len()];
        let begin = loc;
        while loc < bases.len() && (bases[loc] == flowBase || bases[loc] == b'N') {
            loc += 1;
        }
        result.push((loc - begin) as i32);
        if loc == begin {
            periodGuard += 1;
            if periodGuard > order.len() {
                return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: baseArrayToKey periodGuard tripped, on {}, flowOrder: {flowOrder} This probably indicates the presence of a base (value) in the sequence that is not included in the provided flow order",String::from_utf8_lossy(bases))));
            }
        } else {
            periodGuard = 0;
        }
    }
    Ok(result)
}

pub(crate) fn baseArrayToKeySpace(
    bases: &[u8],
    n: usize,
    baseSpacedArrayToConvert: &[u8],
    defaultQual: u8,
    order: &[u8],
) -> HtsResult<Vec<u8>> {
    if bases.len() != baseSpacedArrayToConvert.len() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Read and qual arrays do not match".into(),
        ));
    }
    toKeySpace(bases, n, baseSpacedArrayToConvert, defaultQual, order)
}

fn toKeySpace(
    bases: &[u8],
    n: usize,
    baseSpacedArrayToConvert: &[u8],
    defaultQual: u8,
    order: &[u8],
) -> HtsResult<Vec<u8>> {
    let mut result = vec![0; n];
    if order.is_empty() && !bases.is_empty() {
        return Err(Failure(
            3,
            "java.lang.ArithmeticException: / by zero".into(),
        ));
    }
    let mut loc = 0;
    let mut flowNumber = 0;
    let mut lastQual = defaultQual;
    while loc < bases.len() {
        let flowBase = order[flowNumber % order.len()];
        if bases[loc] == flowBase || bases[loc] == b'N' {
            let mut qual = i8::MAX;
            while loc < bases.len() && (bases[loc] == flowBase || bases[loc] == b'N') {
                qual = qual.min(baseSpacedArrayToConvert[loc] as i8);
                loc += 1;
            }
            lastQual = qual as u8;
        }
        *result.get_mut(flowNumber).ok_or_else(|| {
            Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {flowNumber} out of bounds for length {n}"))
        })? = lastQual;
        flowNumber += 1;
    }
    Ok(result)
}

/// Last base index preceding each flow, including empty flows.
pub fn getKeyToBase(key: &[i32]) -> HtsResult<Vec<i32>> {
    if key.is_empty() {
        return Err(Failure(
            3,
            "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        ));
    }
    let mut result = Vec::with_capacity(key.len());
    result.push(-1_i32);
    for i in 1..key.len() {
        result.push(result[i - 1].wrapping_add(key[i - 1]));
    }
    Ok(result)
}
