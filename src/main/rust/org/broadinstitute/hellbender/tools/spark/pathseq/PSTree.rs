//! Formatting of bounded integer lists in diagnostics.
use std::fmt::Write;

/// Iterate in the caller's set order, including a possible null entry.
/// The original formatter stops after twenty items without an ellipsis.
#[allow(non_snake_case)]
pub fn getAbbreviatedNodeListString<T: Into<Option<i32>>>(
    nodes: impl IntoIterator<Item = T>,
) -> String {
    let mut text = String::from("[");
    for (i, node) in nodes.into_iter().take(20).enumerate() {
        if i != 0 {
            text.push_str(", ");
        }
        match node.into() {
            Some(value) => write!(text, "{value}").expect("writing into String cannot fail"),
            None => text.push_str("null"),
        }
    }
    text.push(']');
    text
}
