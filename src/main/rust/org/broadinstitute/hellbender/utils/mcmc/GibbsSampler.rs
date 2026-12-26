//! Sequential Gibbs sampling over a parameterized state.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    data_collection::DataCollection,
    failure::HtsResult,
    parameter_enum::ParameterEnum,
    parameterized_model::{ParameterizedModel, UpdateMethod},
    parameterized_state::ParameterizedState,
};
use rupicard_jdk::java::util::random::Random;
use std::ops::DerefMut;

const RANDOM_SEED: i64 = 42;
const NUMBER_OF_SAMPLES_PER_LOG_ENTRY: i32 = 25;

pub struct GibbsSampler<'a, V: ParameterEnum, S, T> {
    numSamples: i32,
    numSamplesPerLogEntry: i32,
    model: &'a mut ParameterizedModel<V, S, T>,
    samples: Vec<ParameterizedState<V>>,
    isMCMCRunComplete: bool,
}

impl<'a, V: ParameterEnum, S: DerefMut<Target = ParameterizedState<V>>, T: DataCollection>
    GibbsSampler<'a, V, S, T>
{
    pub fn new(numSamples: i32, model: &'a mut ParameterizedModel<V, S, T>) -> HtsResult<Self> {
        if numSamples <= 0 {
            return Err(illegalArgument("Number of samples must be positive."));
        }
        if model.getUpdateMethod() != UpdateMethod::GIBBS {
            return Err(illegalArgument(
                "ParameterizedModel must be constructed to update using Gibbs sampling.",
            ));
        }
        let mut samples = Vec::with_capacity(numSamples as usize);
        samples.push(model.state());
        Ok(Self {
            numSamples,
            numSamplesPerLogEntry: NUMBER_OF_SAMPLES_PER_LOG_ENTRY,
            model,
            samples,
            isMCMCRunComplete: false,
        })
    }

    pub fn setNumSamplesPerLogEntry(&mut self, n: i32) -> HtsResult<()> {
        if n <= 0 {
            return Err(illegalArgument(
                "Number of samples per log entry must be positive.",
            ));
        }
        self.numSamplesPerLogEntry = n;
        Ok(())
    }

    pub fn runMCMC(&mut self) -> HtsResult<()> {
        // The first draw is the supplied state. Each run starts at seed 42.
        let mut rng = Random::new(RANDOM_SEED);
        for sample in 1..self.numSamples {
            if sample % self.numSamplesPerLogEntry == 0
                && crate::command_line_program_native::infoEnabled()
            {
                eprintln!(
                    "INFO  GibbsSampler - {sample} of {} samples generated.",
                    self.numSamples
                );
            }
            self.model.update(&mut rng)?;
            self.samples.push(self.model.state());
        }
        self.isMCMCRunComplete = true;
        Ok(())
    }

    pub fn getSamples<U: Clone + 'static>(
        &mut self,
        parameterName: V,
        numBurnIn: i32,
    ) -> HtsResult<Vec<U>> {
        if numBurnIn < 0 {
            return Err(illegalArgument(
                "Number of burn-in samples must be non-negative.",
            ));
        }
        if numBurnIn >= self.numSamples {
            return Err(illegalArgument(
                "Number of samples must be greater than number of burn-in samples.",
            ));
        }
        if !self.isMCMCRunComplete {
            self.runMCMC()?;
        }
        self.samples[numBurnIn as usize..self.numSamples as usize]
            .iter()
            .map(|s| s.get::<U>(parameterName).cloned())
            .collect()
    }
}
