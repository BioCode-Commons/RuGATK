//! Read states remain in alignment-start order within each sample.
#![allow(non_snake_case)]
use crate::{
    alignment_state_machine::AlignmentStateMachine, leveling_downsampler::LevelingDownsampler,
    libs_downsampling_info::LIBSDownsamplingInfo, reference_types::HtsResult,
};
use jni::JNIEnv;
pub(crate) struct PerSampleReadStateManager {
    pub(super) states: Vec<AlignmentStateMachine>,
    leveling: Option<(usize, LevelingDownsampler)>,
}
impl PerSampleReadStateManager {
    pub fn new(info: LIBSDownsamplingInfo) -> HtsResult<Self> {
        let target = info.getToCoverage();
        let leveling = if info.isPerformDownsampling() {
            Some((target as usize, LevelingDownsampler::new(target.into(), 1)?))
        } else {
            None
        };
        Ok(Self {
            states: Vec::new(),
            leveling,
        })
    }
    fn groupByAlignmentStart(
        states: &mut Vec<AlignmentStateMachine>,
    ) -> Vec<Vec<AlignmentStateMachine>> {
        let mut groups: Vec<Vec<AlignmentStateMachine>> = Vec::new();
        let mut last = None;
        for state in states.drain(..) {
            if last != Some(state.getGenomeOffset()) {
                groups.push(Vec::new());
                last = Some(state.getGenomeOffset());
            }
            groups.last_mut().expect("created stack").push(state);
        }
        groups
    }
    pub fn addStatesAtNextAlignmentStart(
        &mut self,
        env: &mut JNIEnv,
        new_states: Vec<AlignmentStateMachine>,
    ) -> HtsResult<()> {
        if new_states.is_empty() {
            return Ok(());
        }
        self.states.extend(new_states);
        if let Some((limit, leveling)) = &self.leveling {
            if self.states.len() > *limit {
                let mut groups = Self::groupByAlignmentStart(&mut self.states);
                leveling.levelGroups(env, &mut groups)?;
                self.states.extend(groups.into_iter().flatten());
            }
        }
        Ok(())
    }
    pub fn updateReadStates(&mut self) {
        self.states.retain(|s| s.getCigarOperator().is_some());
    }
}
