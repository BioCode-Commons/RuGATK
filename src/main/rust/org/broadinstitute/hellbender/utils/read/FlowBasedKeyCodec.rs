//! The GATK flow-space encoder used by the germline flow annotations.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};

pub fn baseArrayToKey(bases: &[u8], flowOrder: &str) -> HtsResult<Vec<i32>> {
    let order = flowOrder.as_bytes();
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
