//! Options forwarded to the original gcnvkernel hybrid inference implementation.
#![allow(non_camel_case_types, non_snake_case)]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
use rupicard_jdk::java::lang::double;
use std::fmt;

#[repr(usize)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HybridADVIArgument {
    LEARNING_RATE,
    ADAMAX_BETA_1,
    ADAMAX_BETA_2,
    LOG_EMISSION_SAMPLES_PER_ROUND,
    LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR,
    LOG_EMISSION_SAMPLING_ROUNDS,
    MAX_ADVI_ITER_FIRST_EPOCH,
    MAX_ADVI_ITER_SUBSEQUENT_EPOCHS,
    MIN_TRAINING_EPOCHS,
    MAX_TRAINING_EPOCHS,
    INITIAL_TEMPERATURE,
    NUM_THERMAL_ADVI_ITERS,
    CONVERGENCE_SNR_AVERAGING_WINDOW,
    CONVERGENCE_SNR_TRIGGER_THRESHOLD,
    CONVERGENCE_SNR_COUNTDOWN_WINDOW,
    MAX_CALLING_ITERS,
    CALLER_UPDATE_CONVERGENCE_THRESHOLD,
    CALLER_INTERNAL_ADMIXING_RATE,
    CALLER_EXTERNAL_ADMIXING_RATE,
    DISABLE_SAMPLER,
    DISABLE_CALLER,
    DISABLE_ANNEALING,
}

impl HybridADVIArgument {
    pub const fn values() -> [Self; 22] {
        use HybridADVIArgument::*;
        [
            LEARNING_RATE,
            ADAMAX_BETA_1,
            ADAMAX_BETA_2,
            LOG_EMISSION_SAMPLES_PER_ROUND,
            LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR,
            LOG_EMISSION_SAMPLING_ROUNDS,
            MAX_ADVI_ITER_FIRST_EPOCH,
            MAX_ADVI_ITER_SUBSEQUENT_EPOCHS,
            MIN_TRAINING_EPOCHS,
            MAX_TRAINING_EPOCHS,
            INITIAL_TEMPERATURE,
            NUM_THERMAL_ADVI_ITERS,
            CONVERGENCE_SNR_AVERAGING_WINDOW,
            CONVERGENCE_SNR_TRIGGER_THRESHOLD,
            CONVERGENCE_SNR_COUNTDOWN_WINDOW,
            MAX_CALLING_ITERS,
            CALLER_UPDATE_CONVERGENCE_THRESHOLD,
            CALLER_INTERNAL_ADMIXING_RATE,
            CALLER_EXTERNAL_ADMIXING_RATE,
            DISABLE_SAMPLER,
            DISABLE_CALLER,
            DISABLE_ANNEALING,
        ]
    }

    pub fn pythonArg(self) -> &'static str {
        use HybridADVIArgument::*;
        match self {
            LEARNING_RATE => "learning_rate",
            ADAMAX_BETA_1 => "adamax_beta1",
            ADAMAX_BETA_2 => "adamax_beta2",
            LOG_EMISSION_SAMPLES_PER_ROUND => "log_emission_samples_per_round",
            LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR => "log_emission_sampling_median_rel_error",
            LOG_EMISSION_SAMPLING_ROUNDS => "log_emission_sampling_rounds",
            MAX_ADVI_ITER_FIRST_EPOCH => "max_advi_iter_first_epoch",
            MAX_ADVI_ITER_SUBSEQUENT_EPOCHS => "max_advi_iter_subsequent_epochs",
            MIN_TRAINING_EPOCHS => "min_training_epochs",
            MAX_TRAINING_EPOCHS => "max_training_epochs",
            INITIAL_TEMPERATURE => "initial_temperature",
            NUM_THERMAL_ADVI_ITERS => "num_thermal_advi_iters",
            CONVERGENCE_SNR_AVERAGING_WINDOW => "convergence_snr_averaging_window",
            CONVERGENCE_SNR_TRIGGER_THRESHOLD => "convergence_snr_trigger_threshold",
            CONVERGENCE_SNR_COUNTDOWN_WINDOW => "convergence_snr_countdown_window",
            MAX_CALLING_ITERS => "max_calling_iters",
            CALLER_UPDATE_CONVERGENCE_THRESHOLD => "caller_update_convergence_threshold",
            CALLER_INTERNAL_ADMIXING_RATE => "caller_internal_admixing_rate",
            CALLER_EXTERNAL_ADMIXING_RATE => "caller_external_admixing_rate",
            DISABLE_SAMPLER => "disable_sampler",
            DISABLE_CALLER => "disable_caller",
            DISABLE_ANNEALING => "disable_annealing",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Value {
    Double(f64),
    Integer(i32),
    Boolean(bool),
}

impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Double(v) => f.write_str(&double::toString(v)),
            Self::Integer(v) => write!(f, "{v}"),
            Self::Boolean(v) => write!(f, "{v}"),
        }
    }
}

/// Default Java %e uses seven significant decimal digits, ties rounded up,
/// and a signed exponent with at least two digits.
pub(crate) fn scientific(value: f64) -> String {
    let text = double::toString(value);
    if !value.is_finite() {
        return text;
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    let positive = text.trim_start_matches('-');
    let (mantissa, e) = positive.split_once('E').map_or((positive, 0), |(m, e)| {
        (m, e.parse::<i32>().expect("Double.toString exponent"))
    });
    let decimal = mantissa.find('.').unwrap_or(mantissa.len()) as i32;
    let mut digits = mantissa
        .bytes()
        .filter(|&v| v != b'.')
        .skip_while(|&v| v == b'0');
    let leading = mantissa
        .bytes()
        .filter(|&v| v != b'.')
        .take_while(|&v| v == b'0')
        .count() as i32;
    let mut exponent = if value == 0.0 {
        0
    } else {
        e + decimal - leading - 1
    };
    let mut number = 0_u32;
    for _ in 0..7 {
        number = 10 * number + u32::from(digits.next().unwrap_or(b'0') - b'0');
    }
    if digits.next().is_some_and(|v| v >= b'5') {
        number += 1;
    }
    if number == 10_000_000 {
        number /= 10;
        exponent += 1;
    }
    format!(
        "{sign}{}.{:06}e{exponent:+03}",
        number / 1_000_000,
        number % 1_000_000
    )
}

pub trait HybridADVIArgumentCollection {
    fn getDefaultValue(&self, arg: HybridADVIArgument) -> Value;
    fn overrides(&self) -> &[Option<Value>; 22];
    fn overridesMut(&mut self) -> &mut [Option<Value>; 22];

    fn set(&mut self, arg: HybridADVIArgument, value: Value) -> HtsResult<()> {
        if std::mem::discriminant(&value) != std::mem::discriminant(&self.getDefaultValue(arg)) {
            return Err(illegalArgument(format!(
                "Incorrect type for {}",
                arg.pythonArg()
            )));
        }
        self.overridesMut()[arg as usize] = Some(value);
        Ok(())
    }

    // In GATK 4.7, domain validation is delegated to HybridInferenceParameters.
    fn validate(&self) {}

    fn generatePythonArguments(&self) -> Vec<String> {
        use HybridADVIArgument::*;
        let mut order = HybridADVIArgument::values();
        order.swap(
            LOG_EMISSION_SAMPLING_MEDIAN_REL_ERROR as usize,
            LOG_EMISSION_SAMPLING_ROUNDS as usize,
        );
        order.swap(DISABLE_SAMPLER as usize, DISABLE_CALLER as usize);
        order
            .into_iter()
            .map(|arg| {
                let value =
                    self.overrides()[arg as usize].unwrap_or_else(|| self.getDefaultValue(arg));
                let text = match value {
                    Value::Double(v) => scientific(v),
                    _ => value.to_string(),
                };
                format!("--{}={text}", arg.pythonArg())
            })
            .collect()
    }
}
