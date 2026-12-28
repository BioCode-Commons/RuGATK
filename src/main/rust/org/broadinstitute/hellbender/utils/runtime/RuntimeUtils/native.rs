//! RuntimeUtils methods using the class metadata supplied to Barclay.
#![allow(non_snake_case)]
use rupicard_barclay::help::{Class, ClassKind};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::borrow::Cow;

/// ClassKind::Command denotes a subclass of Picard's CommandLineProgram.
/// A GATK command may have program properties without being a Picard command.
pub fn toolDisplayName(toolClass: Option<&Class>) -> JResult<Cow<'_, str>> {
    let class = toolClass.ok_or_else(|| JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some("A valid class is required to get a display name".into()),
    })?;
    Ok(if class.kind == ClassKind::Command {
        Cow::Owned(format!("{} (Picard)", class.simple_name))
    } else {
        Cow::Borrowed(&class.simple_name)
    })
}
