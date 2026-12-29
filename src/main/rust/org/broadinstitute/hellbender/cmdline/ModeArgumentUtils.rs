//! Apply mode defaults without changing Barclay's original command line.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    logging_utils::LoggingUtils,
};
use ruhtsjdk::htsjdk::samtools::util::LogLevel;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

const OWNER: &str = "ModeArgumentUtils";

/// Bind only unset fields. A nested command can reuse the same defaults
/// without a separate command-line validation notice by passing no mode name.
pub fn setArgValues<const N: usize>(
    args: &ParsedArguments<'_>,
    fields: &[ArgumentSpec<'_>],
    argValues: &[(&str, &str); N],
    modeName: Option<&str>,
    mut setValue: impl FnMut(&str, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    // Keep the canonical name at its original preset position. This also
    // records assignments made through a short alias earlier in this call.
    let mut assigned = [None; N];
    for (i, &(alias, value)) in argValues.iter().enumerate() {
        let field = fields.iter().rev()
            .find(|f| f.name == alias || (!f.short.is_empty() && f.short == alias))
            .ok_or_else(|| Failure(3, format!(
                "java.lang.IllegalArgumentException: alias not found: {alias}"
            )))?;
        // Explicit false, zero and cleared collections are all present.
        if args.has(field.name) || assigned[..i].contains(&Some(field.name)) {
            if let Some(mode) = modeName {
                LoggingUtils::logDuringParsing(LogLevel::INFO, OWNER, format_args!(
                    "parameter not set by the '{mode}' argument mode, as it was already set on the command line: {alias}"
                ));
            }
        } else {
            setValue(field.name, value)?;
            assigned[i] = Some(field.name);
        }
    }
    if let Some(mode) = modeName {
        logModeNotice(argValues, &assigned, mode);
    }
    Ok(())
}

fn logModeNotice(values: &[(&str, &str)], assigned: &[Option<&str>], mode: &str) {
    const BORDER: &str = "*************************************************************************";
    let warn = |text: &str| {
        LoggingUtils::logDuringParsing(LogLevel::WARNING, OWNER, format_args!("{text}"));
    };
    let padded = |name: &str, value: &str| {
        // Formatter's %-69s measures UTF-16 code units and never truncates.
        let width = 66usize.saturating_sub(name.encode_utf16().count() + value.encode_utf16().count());
        LoggingUtils::logDuringParsing(
            LogLevel::WARNING, OWNER, format_args!("* --{name} {value}{:width$} *", ""),
        );
    };
    warn(BORDER);
    padded(mode, "was enabled");
    warn("* The following arguments have had their inputs overwritten:            *");
    for (&(alias, value), name) in values.iter().zip(assigned) {
        if name.is_some() {
            padded(alias, value);
        }
    }
    warn("*                                                                       *");
    warn("* If you would like to run this mode with different inputs for any      *");
    warn("* of the above arguments please manually construct the command or       *");
    warn("* add your specific inputs after the mode argument. This mode           *");
    warn("* will not override inputs explicitly provided.                         *");
    warn(BORDER);
}
