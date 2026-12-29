//! Internal errors use exit status 3 and include the exception name in the
//! primary diagnostic. Keep any caller-supplied cause separate from that text.
#![allow(non_snake_case)]

use crate::failure::Failure;
use std::fmt::Display;

pub const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
pub const SHOULD_NEVER_REACH_HERE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";
pub const MISSING_READ_FIELD: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$MissingReadField";
pub const READ_ATTRIBUTE_TYPE_MISMATCH: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch";

pub enum MissingFieldDetail<'a> {
    None,
    Message(&'a str),
    Read(&'a str),
}

pub enum AttributeDetail<'a> {
    None,
    Value { class: &'a str, value: &'a str },
}

/// Constructors return the same failure type as the rest of the CLI.
pub enum GATKException {}

impl GATKException {
    pub fn new(message: impl Display) -> Failure {
        Failure(3, format!("{GATK_EXCEPTION}: {message}"))
    }

    pub fn with_cause(message: impl Display, cause: impl ToString) -> Failure {
        let mut error = Self::new(message);
        error.2 = Some(cause.to_string());
        error
    }

    pub fn ShouldNeverReachHereException(message: Option<&str>) -> Failure {
        let message = message.unwrap_or("Should never reach here.");
        Failure(3, format!("{SHOULD_NEVER_REACH_HERE}: {message}"))
    }

    pub fn MissingReadField(field: &str, detail: MissingFieldDetail<'_>) -> Failure {
        let mut text = format!("{MISSING_READ_FIELD}: Attempted to access field \"{field}\" in read");
        if let MissingFieldDetail::Read(read) = detail {
            text.push(' ');
            text.push_str(read);
        }
        text.push_str(", but field is not present");
        if let MissingFieldDetail::Message(reason) = detail {
            text.push_str(". ");
            text.push_str(reason);
        }
        Failure(3, text)
    }

    pub fn ReadAttributeTypeMismatch(attribute: &str, target: &str) -> Failure {
        Failure(3, format!(
            "{READ_ATTRIBUTE_TYPE_MISMATCH}: Attribute {attribute} not of (or convertible to) type {target}"
        ))
    }

    // The overload accepting a record and a throwable passes the throwable
    // as an unused formatting argument. Only the value overload adds details.
    pub fn record_type_mismatch(
        name: &str,
        contig: &str,
        start: i32,
        attribute: &str,
        target: &str,
        detail: AttributeDetail<'_>,
    ) -> Failure {
        let mut text = format!(
            "{READ_ATTRIBUTE_TYPE_MISMATCH}: In read {name} @ {contig}:{start} attribute {attribute} not of (or convertible to) type {target}"
        );
        if let AttributeDetail::Value { class, value } = detail {
            text.push_str(&format!(": class is '{class}' and value is '{value}'"));
        }
        Failure(3, text)
    }
}
