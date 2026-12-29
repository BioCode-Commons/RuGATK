//! General string and list helpers only.
#![allow(non_snake_case)]

use crate::failure::Failure;
use rupicard_jdk::java::lang::j_str::{JStr, JavaValueOf};

/// Like String.split(",") with a zero limit, discard trailing empty
/// fields while retaining leading and interior ones. Null and empty
/// arguments both denote an empty list.
pub fn parseCommaDelimitedArgList(arg: Option<&JStr>) -> Vec<JStr> {
    const COMMA: u16 = b',' as u16;
    let Some(arg) = arg else { return Vec::new() };
    let units = arg.as_units();
    let Some(last) = units.iter().rposition(|&c| c != COMMA) else {
        return Vec::new();
    };
    units[..=last].split(|&c| c == COMMA).map(JStr::from_slice).collect()
}

/// Emit one warning in collection order. Use Option<T> for nullable items.
/// An empty collection never invokes or requires the logging callback.
pub fn logItemizedWarning<T: JavaValueOf>(
    logger: Option<&mut dyn FnMut(&JStr)>,
    items: Option<&[T]>,
    warning: Option<&JStr>,
) -> Result<(), Failure> {
    let items = items.ok_or_else(|| Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "java.util.Collection.isEmpty()" because "items" is null"#.into(),
    ))?;
    let Some((first, rest)) = items.split_first() else { return Ok(()) };
    let mut message = JStr::new();
    message.push_value(&warning);
    message.push_str(" : ");
    message.push_value(first);
    for item in rest {
        message.push_str(", ");
        message.push_value(item);
    }
    let warn = logger.ok_or_else(|| Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "org.apache.logging.log4j.Logger.warn(String)" because "logger" is null"#.into(),
    ))?;
    warn(&message);
    Ok(())
}
