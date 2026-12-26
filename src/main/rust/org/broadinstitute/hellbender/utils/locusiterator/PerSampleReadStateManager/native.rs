//! Track active stacks at alignment starts. Positions already emitted by
//! the streaming context iterator are unaffected by later leveling.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, leveling_downsampler_native::LevelingDownsampler};
use commons_math::random::Well19937c;
use std::{cell::Cell, rc::Rc};

pub(crate) struct ActiveState {
    pub(crate) end: i32,
    pub(crate) lastIncluded: Rc<Cell<i32>>,
}

pub(crate) struct PerSampleReadStateManager {
    groups: Vec<Vec<ActiveState>>,
    leveling: LevelingDownsampler,
}

impl PerSampleReadStateManager {
    pub(crate) fn new(target: i32) -> Self {
        Self { groups: Vec::new(), leveling: LevelingDownsampler::new(target) }
    }

    pub(crate) fn clear(&mut self) {
        self.groups.clear();
    }

    pub(crate) fn addStatesAtNextAlignmentStart(
        &mut self, start: i32, states: Vec<ActiveState>, random: &mut Well19937c,
    ) -> HtsResult<()> {
        if states.is_empty() {
            return Ok(());
        }
        for group in &mut self.groups {
            group.retain(|read| read.end >= start);
        }
        self.groups.retain(|group| !group.is_empty());
        self.groups.push(states);
        self.leveling.levelGroups(&mut self.groups, random, |read| {
            read.lastIncluded.set(start - 1);
        })
    }
}
