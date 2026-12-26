#![allow(non_snake_case)]
use crate::hybrid_advi_argument_collection::{
    HybridADVIArgument, HybridADVIArgumentCollection, Value,
};

#[derive(Clone, Debug, Default)]
pub struct GermlineContigPloidyHybridADVIArgumentCollection {
    overrides: [Option<Value>; 22],
}

impl HybridADVIArgumentCollection for GermlineContigPloidyHybridADVIArgumentCollection {
    fn getDefaultValue(&self, arg: HybridADVIArgument) -> Value {
        use HybridADVIArgument::*;
        use Value::*;
        match arg {
            LEARNING_RATE => Double(0.05),
            ADAMAX_BETA_1 => Double(0.9),
            ADAMAX_BETA_2 => Double(0.999),
            LOG_EMISSION_SAMPLES_PER_ROUND => Integer(2000),
            LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR => Double(0.0005),
            LOG_EMISSION_SAMPLING_ROUNDS => Integer(100),
            MAX_ADVI_ITER_FIRST_EPOCH => Integer(1000),
            MAX_ADVI_ITER_SUBSEQUENT_EPOCHS => Integer(1000),
            MIN_TRAINING_EPOCHS => Integer(20),
            MAX_TRAINING_EPOCHS => Integer(100),
            INITIAL_TEMPERATURE => Double(2.0),
            NUM_THERMAL_ADVI_ITERS => Integer(5000),
            CONVERGENCE_SNR_AVERAGING_WINDOW => Integer(5000),
            CONVERGENCE_SNR_TRIGGER_THRESHOLD => Double(0.1),
            CONVERGENCE_SNR_COUNTDOWN_WINDOW => Integer(10),
            MAX_CALLING_ITERS => Integer(1),
            CALLER_UPDATE_CONVERGENCE_THRESHOLD => Double(0.001),
            CALLER_INTERNAL_ADMIXING_RATE => Double(0.75),
            CALLER_EXTERNAL_ADMIXING_RATE => Double(0.75),
            DISABLE_SAMPLER | DISABLE_CALLER | DISABLE_ANNEALING => Boolean(false),
        }
    }
    fn overrides(&self) -> &[Option<Value>; 22] {
        &self.overrides
    }
    fn overridesMut(&mut self) -> &mut [Option<Value>; 22] {
        &mut self.overrides
    }
}
