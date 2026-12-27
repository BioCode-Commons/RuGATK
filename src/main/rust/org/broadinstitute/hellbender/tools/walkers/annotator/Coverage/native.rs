//! INFO/DP uses all retained evidence, even reads with uninformative
//! likelihoods. Java returns a string attribute for every nonzero depth.
#![allow(non_snake_case)]
use crate::genotyping_data::ReadLikelihoods;

pub fn annotate(likelihoods: Option<&dyn ReadLikelihoods>) -> Option<String> {
    let likelihoods = likelihoods?;
    let depth = (0..likelihoods.sampleCount()).fold(0_i32, |sum, i| {
        sum.wrapping_add(likelihoods.sampleMatrix(i).evidenceCount as i32)
    });
    (depth != 0).then(|| depth.to_string())
}
