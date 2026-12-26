#![allow(non_snake_case)]
use crate::hybrid_advi_argument_collection::{
    HybridADVIArgument, HybridADVIArgumentCollection, Value,
};

#[derive(Clone, Debug, Default)]
pub struct GermlineCNVHybridADVIArgumentCollection {
    overrides: [Option<Value>; 22],
}

impl HybridADVIArgumentCollection for GermlineCNVHybridADVIArgumentCollection {
    fn getDefaultValue(&self, arg: HybridADVIArgument) -> Value {
        use HybridADVIArgument::*;
        use Value::*;
        match arg {
            LEARNING_RATE => Double(0.01),
            ADAMAX_BETA_1 => Double(0.9),
            ADAMAX_BETA_2 => Double(0.99),
            LOG_EMISSION_SAMPLES_PER_ROUND => Integer(50),
            LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR => Double(0.005),
            LOG_EMISSION_SAMPLING_ROUNDS => Integer(10),
            MAX_ADVI_ITER_FIRST_EPOCH => Integer(5000),
            MAX_ADVI_ITER_SUBSEQUENT_EPOCHS => Integer(200),
            MIN_TRAINING_EPOCHS => Integer(10),
            MAX_TRAINING_EPOCHS => Integer(50),
            INITIAL_TEMPERATURE => Double(1.5),
            NUM_THERMAL_ADVI_ITERS => Integer(2500),
            CONVERGENCE_SNR_AVERAGING_WINDOW => Integer(500),
            CONVERGENCE_SNR_TRIGGER_THRESHOLD => Double(0.1),
            CONVERGENCE_SNR_COUNTDOWN_WINDOW => Integer(10),
            MAX_CALLING_ITERS => Integer(10),
            CALLER_UPDATE_CONVERGENCE_THRESHOLD => Double(0.001),
            CALLER_INTERNAL_ADMIXING_RATE => Double(0.75),
            CALLER_EXTERNAL_ADMIXING_RATE => Double(1.0),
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
