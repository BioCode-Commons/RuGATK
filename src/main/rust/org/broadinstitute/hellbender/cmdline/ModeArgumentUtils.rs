//! Mode defaults are applied after the original command line has been captured.
#![allow(non_snake_case)]
use crate::{
    command_line_program::Argument,
    java_stack_trace::Site,
    logging_utils,
    reference_types::{Failure, HtsResult},
};
use jni::JNIEnv;

const OWNER: &str = "org.broadinstitute.hellbender.cmdline.ModeArgumentUtils";

fn hasBeenSet(explicit: &[(&Argument, Vec<String>)], field: &Argument) -> bool {
    explicit.iter().any(|(arg, _)| arg.name == field.name)
}

fn setValue(
    env: &mut JNIEnv,
    field: &Argument,
    value: &str,
    bind: &mut impl FnMut(&mut JNIEnv, &Argument, Vec<String>) -> HtsResult<()>,
) -> HtsResult<()> {
    bind(env, field, vec![value.to_owned()])
}

pub(crate) fn setArgValues(
    env: &mut JNIEnv,
    fields: &[Argument],
    explicit: &[(&Argument, Vec<String>)],
    argValues: &[(&str, &str)],
    modeName: &str,
    mut bind: impl FnMut(&mut JNIEnv, &Argument, Vec<String>) -> HtsResult<()>,
) -> HtsResult<()> {
    // Iterate in preset order. Both the short and long aliases address the
    // same definition, including values set earlier by the current preset.
    let mut modifiedArgs = Vec::with_capacity(argValues.len());
    let mut assigned = Vec::with_capacity(argValues.len());
    for &(alias, value) in argValues {
        let field = fields
            .iter()
            .find(|f| f.name == alias || f.short == alias)
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("java.lang.IllegalArgumentException: alias not found: {alias}"),
                )
                .at_runtime(&[
                    Site::new(OWNER, "setValue", "ModeArgumentUtils.java", 84),
                    Site::new(OWNER, "setArgValues", "ModeArgumentUtils.java", 59),
                ])
            })?;
        if hasBeenSet(explicit, field) || assigned.contains(&field.name) {
            logging_utils::log(env, OWNER, "info", &format!(
                "parameter not set by the '{modeName}' argument mode, as it was already set on the command line: {alias}"
            ))?;
        } else {
            setValue(env, field, value, &mut bind)?;
            modifiedArgs.push((alias, value));
            assigned.push(field.name);
        }
    }
    logModeNotice(env, &modifiedArgs, modeName)
}

fn logModeNotice(env: &mut JNIEnv, modified: &[(&str, &str)], modeName: &str) -> HtsResult<()> {
    const BORDER: &str =
        "*************************************************************************";
    let warn = |env: &mut JNIEnv, message: &str| logging_utils::log(env, OWNER, "warn", message);
    let padded = |env: &mut JNIEnv, message: String| {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let text = env.new_string(message)?;
            let line = logging_utils::format(env, "* %-69s *", &[&text])?;
            warn(env, &line)
        })
    };
    warn(env, BORDER)?;
    padded(env, format!("--{modeName} was enabled"))?;
    warn(
        env,
        "* The following arguments have had their inputs overwritten:            *",
    )?;
    for (name, value) in modified {
        padded(env, format!("--{name} {value}"))?;
    }
    warn(
        env,
        "*                                                                       *",
    )?;
    warn(
        env,
        "* If you would like to run this mode with different inputs for any      *",
    )?;
    warn(
        env,
        "* of the above arguments please manually construct the command or       *",
    )?;
    warn(
        env,
        "* add your specific inputs after the mode argument. This mode           *",
    )?;
    warn(
        env,
        "* will not override inputs explicitly provided.                         *",
    )?;
    warn(env, BORDER)
}
