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

// Shared CLI options for the two gCNV callers.
use crate::copy_number_argument_validation_utils::integer;
use crate::failure::Failure;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::j_str::JStr;

const HYBRID_NAMES: [&str; 22] = [
    "learning-rate",
    "adamax-beta-1",
    "adamax-beta-2",
    "log-emission-samples-per-round",
    "log-emission-sampling-median-rel-error",
    "log-emission-sampling-rounds",
    "max-advi-iter-first-epoch",
    "max-advi-iter-subsequent-epochs",
    "min-training-epochs",
    "max-training-epochs",
    "initial-temperature",
    "num-thermal-advi-iters",
    "convergence-snr-averaging-window",
    "convergence-snr-trigger-threshold",
    "convergence-snr-countdown-window",
    "max-calling-iters",
    "caller-update-convergence-threshold",
    "caller-internal-admixing-rate",
    "caller-external-admixing-rate",
    "disable-sampler",
    "disable-caller",
    "disable-annealing",
];

pub(crate) fn boundInteger(
    args: &ParsedArguments,
    name: &str,
    default: i32,
    minimum: i32,
) -> HtsResult<i32> {
    let value = integer(args, name, default)?;
    if value < minimum {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: {value}. minimum allowed value {minimum}"),
        ));
    }
    Ok(value)
}

pub(crate) fn argumentDouble(args: &ParsedArguments, name: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    let value=double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
    let bounded = matches!(
        name,
        "adamax-beta-1" | "adamax-beta-2" | "mapping-error-rate" | "p-alt" | "p-active"
    );
    if value < 0.0 || (bounded && value > 1.0) {
        let reason = if bounded {
            "allowed range [0.0, 1.0]."
        } else {
            "minimum allowed value 0.0"
        };
        return Err(Failure(
            1,
            format!(
                "Argument {name} has a bad value: {}. {reason}",
                double::toString(value)
            ),
        ));
    }
    Ok(value)
}

pub(crate) fn instanceMain<T: HybridADVIArgumentCollection>(
    raw: &[impl AsRef<std::ffi::OsStr>],
    extra: &[Spec<'static>],
    usage: crate::main_program::ToolUsage,
    mut hybrid: T,
    run: impl FnOnce(&ParsedArguments, T) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut specs = vec![
        Spec::new("input", "I", false, true).required(),
        Spec::new("output", "O", false, false).required(),
        Spec::new("output-prefix", "", false, false).required(),
        Spec::new("model", "", false, false),
        Spec::new("sample-psi-scale", "", false, false),
        Spec::new("mapping-error-rate", "", false, false),
        Spec::new("intervals", "L", false, true).suppress_file_expansion(),
        Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
        Spec::new("interval-set-rule", "isr", false, false),
        Spec::new("interval-merging-rule", "imr", false, false),
        Spec::new("interval-padding", "ip", false, false),
        Spec::new("interval-exclusion-padding", "ixp", false, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new("tmp-dir", "", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("verbosity", "", false, false),
    ];
    specs.extend_from_slice(extra);
    for arg in HybridADVIArgument::values() {
        specs.push(Spec::new(
            HYBRID_NAMES[arg as usize],
            "",
            matches!(hybrid.getDefaultValue(arg), Value::Boolean(_)),
            false,
        ));
    }
    let words = raw
        .iter()
        .map(|v| {
            v.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let _config = crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(&words)?;
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(&words)
        .map_err(|e| Failure(1, e.message))?;
    if usage.handle_special_arguments(&parsed)? {
        return Ok(());
    }
    for arg in HybridADVIArgument::values() {
        let name = HYBRID_NAMES[arg as usize];
        let Some(s) = parsed.get(name) else {
            continue;
        };
        let value = match hybrid.getDefaultValue(arg) {
            Value::Integer(i) => Value::Integer(boundInteger(&parsed, name, i, 0)?),
            Value::Double(d) => Value::Double(argumentDouble(&parsed, name, d)?),
            Value::Boolean(_) => Value::Boolean(s.eq_ignore_ascii_case("true")),
        };
        hybrid.set(arg, value)?;
    }
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    run(&parsed, hybrid)
}
