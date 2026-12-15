//! Level successive stacks in alignment-start order. Retain input order
//! within a sampled stack, irrespective of the permutation order.
#![allow(non_snake_case)]
use crate::{
    math_utils::sampleIndicesWithoutReplacement,
    reference_types::{Failure, HtsResult},
};
use jni::JNIEnv;
pub struct LevelingDownsampler {
    targetSize: usize,
    minElementsPerStack: usize,
}
impl LevelingDownsampler {
    pub fn new(targetSize: i64, minElementsPerStack: i32) -> HtsResult<Self> {
        if targetSize < 0 {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: targetSize must be >= 0 but got {targetSize}")));
        }
        if minElementsPerStack < 0 {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: minElementsPerStack must be >= 0 but got {minElementsPerStack}")));
        }
        Ok(Self {
            targetSize: targetSize as usize,
            minElementsPerStack: minElementsPerStack as usize,
        })
    }
    pub fn levelGroups<T>(&self, env: &mut JNIEnv, groups: &mut [Vec<T>]) -> HtsResult<()> {
        let mut sizes: Vec<_> = groups.iter().map(Vec::len).collect();
        let total: usize = sizes.iter().sum();
        if total <= self.targetSize {
            return Ok(());
        }
        let mut remaining = total - self.targetSize;
        let mut index = 0;
        let mut skipped = 0;
        while remaining > 0 && skipped < sizes.len() {
            if sizes[index] > self.minElementsPerStack {
                sizes[index] -= 1;
                remaining -= 1;
                skipped = 0;
            } else {
                skipped += 1;
            }
            index = (index + 1) % sizes.len();
        }
        for (group, n) in groups.iter_mut().zip(sizes) {
            Self::downsampleOneGroup(env, group, n)?;
        }
        Ok(())
    }
    fn downsampleOneGroup<T>(env: &mut JNIEnv, group: &mut Vec<T>, n: usize) -> HtsResult<()> {
        if n >= group.len() {
            return Ok(());
        }
        let mut keep = vec![false; group.len()];
        for index in sampleIndicesWithoutReplacement(env, group.len() as i32, n as i32)? {
            keep[index as usize] = true;
        }
        let mut flags = keep.into_iter();
        group.retain(|_| flags.next().expect("one flag per input"));
        Ok(())
    }
}
