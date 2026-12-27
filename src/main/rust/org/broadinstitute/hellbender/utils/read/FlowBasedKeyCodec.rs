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

/// Convert per-base scores to flow scores. Empty flows carry the preceding
/// score, whereas unused trailing slots keep Java's zero initialization.
#[cfg(feature = "htsjdk-jni")]
pub fn baseArrayToKeySpace(
    env: &mut jni::JNIEnv,
    bases: &[u8],
    keyLength: i32,
    baseSpacedArrayToConvert: &[u8],
    defaultQual: u8,
    flowOrder: &jni::objects::JString,
) -> HtsResult<Vec<u8>> {
    use crate::instance_method::invoke;
    if bases.len() != baseSpacedArrayToConvert.len() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Read and qual arrays do not match".into(),
        ));
    }
    let n = usize::try_from(keyLength).map_err(|_| {
        Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {keyLength}"),
        )
    })?;
    let bytes = invoke!(env, flowOrder, "getBytes", "()[B", &[])?.l()?;
    let bytes = env.auto_local(jni::objects::JByteArray::from(bytes));
    let order = env.convert_byte_array(&*bytes)?;
    toKeySpace(bases, n, baseSpacedArrayToConvert, defaultQual, &order)
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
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

/// The Java codec narrows charAt to a byte here, unlike getBytes in baseArrayToKey.
#[cfg(feature = "htsjdk-jni")]
pub fn getFlowToBase(
    env: &mut jni::JNIEnv,
    flowOrder: &jni::objects::JString,
    expectedLength: i32,
) -> HtsResult<Vec<u8>> {
    use crate::instance_method::invoke;
    let n = usize::try_from(expectedLength).map_err(|_| {
        Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {expectedLength}"),
        )
    })?;
    let mut result = Vec::with_capacity(n);
    if n == 0 {
        return Ok(result);
    }
    let period = invoke!(env, flowOrder, "length", "()I", &[])?.i()? as usize;
    if period == 0 {
        return Err(Failure(
            3,
            "java.lang.ArithmeticException: / by zero".into(),
        ));
    }
    let prefix = n.min(period);
    if prefix <= 8 {
        for i in 0..prefix {
            let c = invoke!(env, flowOrder, "charAt", "(I)C", &[(i as i32).into()])?.c()?;
            result.push(c as u8);
        }
    } else {
        // String.getChars copies the same UTF-16 units as charAt, including
        // unpaired surrogates. Java's (byte) cast keeps only the low byte.
        const BLOCK: usize = 256;
        let chars = env.new_char_array(prefix.min(BLOCK) as i32)?;
        let chars = env.auto_local(chars);
        let mut units = [0_u16; BLOCK];
        for start in (0..prefix).step_by(BLOCK) {
            let end = (start + BLOCK).min(prefix);
            invoke!(
                env,
                flowOrder,
                "getChars",
                "(II[CI)V",
                &[
                    (start as i32).into(),
                    (end as i32).into(),
                    (&*chars).into(),
                    0.into()
                ]
            )?;
            let chunk = &mut units[..end - start];
            env.get_char_array_region(&*chars, 0, chunk)?;
            result.extend(chunk.iter().map(|&unit| unit as u8));
        }
    }
    for i in period..n {
        result.push(result[i - period]);
    }
    Ok(result)
}
