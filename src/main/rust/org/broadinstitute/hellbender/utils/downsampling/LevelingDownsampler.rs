//! LevelingDownsampler for LIBS, which retains at least one read in every stack.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, math_utils_native::sampleIndicesWithoutReplacement};
use commons_math::random::Well19937c;

pub(crate) struct LevelingDownsampler {
    targetSize: usize,
    groupSizes: Vec<usize>,
    keep: Vec<bool>,
}

impl LevelingDownsampler {
    pub(crate) fn new(targetSize: i32) -> Self {
        Self { targetSize: targetSize as usize, groupSizes: Vec::new(), keep: Vec::new() }
    }

    pub(crate) fn levelGroups<T>(
        &mut self,
        groups: &mut [Vec<T>],
        random: &mut Well19937c,
        mut discard: impl FnMut(&T),
    ) -> HtsResult<()> {
        self.groupSizes.clear();
        self.groupSizes.extend(groups.iter().map(Vec::len));
        let total = self.groupSizes.iter().sum::<usize>();
        // The Java loop stops once a complete pass has discarded nothing.
        let mut remaining = total.saturating_sub(self.targetSize.max(groups.len()));
        while remaining > 0 {
            for size in &mut self.groupSizes {
                if *size > 1 {
                    *size -= 1;
                    remaining -= 1;
                    if remaining == 0 {
                        break;
                    }
                }
            }
        }
        for (group, &n) in groups.iter_mut().zip(&self.groupSizes) {
            if n < group.len() {
                Self::downsampleOneGroup(group, n, &mut self.keep, random, &mut discard)?;
            }
        }
        Ok(())
    }

    fn downsampleOneGroup<T>(
        group: &mut Vec<T>, n: usize, keep: &mut Vec<bool>,
        random: &mut Well19937c, discard: &mut impl FnMut(&T),
    ) -> HtsResult<()> {
        keep.clear();
        keep.resize(group.len(), false);
        for index in sampleIndicesWithoutReplacement(random, group.len() as i32, n as i32)? {
            keep[index as usize] = true;
        }
        let mut mask = keep.iter();
        group.retain(|entry| {
            let selected = *mask.next().expect("one bit per active state");
            if !selected {
                discard(entry);
            }
            selected
        });
        Ok(())
    }
}
