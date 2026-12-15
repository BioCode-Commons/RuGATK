//! Native GATKException hierarchy. The stack bridge retains the real cause and
//! any suppressed exceptions until the CLI renders the logical exception type.
use crate::{
    java_stack_trace::{wrap_native_cause, Site},
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub(crate) const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
pub(crate) const SHOULD_NEVER_REACH_HERE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";
pub(crate) const MISSING_READ_FIELD: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$MissingReadField";
pub(crate) const READ_ATTRIBUTE_TYPE_MISMATCH: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch";

pub(crate) struct GATKException {
    class: &'static str,
    message: String,
}

impl GATKException {
    pub(crate) fn new(message: String) -> Self {
        Self { class: GATK_EXCEPTION, message }
    }

    pub(crate) fn into_failure(self) -> Failure {
        Failure(3, format!("{}: {}", self.class, self.message))
    }

    pub(crate) fn raise(
        self,
        env: &mut JNIEnv,
        cause: &JObject,
        site: Site,
    ) -> HtsResult<Failure> {
        let message = env.new_string(self.message)?;
        wrap_native_cause(env, cause, &message, self.class, site)
    }

    #[allow(non_snake_case)]
    pub(crate) fn ShouldNeverReachHereException(message: Option<String>) -> Self {
        Self {
            class: SHOULD_NEVER_REACH_HERE,
            message: message.unwrap_or_else(|| "Should never reach here.".into()),
        }
    }

    // No upstream production caller currently throws this subtype. The read
    // overload uses the GATKRead display string, not SAMRecord.toString().
    #[allow(dead_code, non_snake_case)]
    pub(crate) fn MissingReadField(field: &str, detail: MissingFieldDetail<'_>) -> Self {
        let mut message = format!("Attempted to access field \"{field}\" in read");
        if let MissingFieldDetail::Read(read) = detail {
            message.push(' ');
            message.push_str(read);
        }
        message.push_str(", but field is not present");
        if let MissingFieldDetail::Message(reason) = detail {
            message.push_str(". ");
            message.push_str(reason);
        }
        Self { class: MISSING_READ_FIELD, message }
    }

    #[allow(non_snake_case)]
    pub(crate) fn ReadAttributeTypeMismatch(attribute: &str, target: &str) -> Self {
        Self {
            class: READ_ATTRIBUTE_TYPE_MISMATCH,
            message: format!("Attribute {attribute} not of (or convertible to) type {target}"),
        }
    }

    // The SAMRecord + Throwable overload passes its final argument to
    // String.format without a placeholder. It does not set a cause.
    #[allow(dead_code)]
    pub(crate) fn record_type_mismatch(
        name: &str,
        contig: &str,
        start: i32,
        attribute: &str,
        target: &str,
        detail: AttributeDetail<'_>,
    ) -> Self {
        let mut message = format!(
            "In read {name} @ {contig}:{start} attribute {attribute} not of (or convertible to) type {target}"
        );
        if let AttributeDetail::Value { class, value } = detail {
            message.push_str(&format!(": class is '{class}' and value is '{value}'"));
        }
        Self { class: READ_ATTRIBUTE_TYPE_MISMATCH, message }
    }
}

#[allow(dead_code)]
pub(crate) enum MissingFieldDetail<'a> {
    None,
    Message(&'a str),
    Read(&'a str),
}

#[allow(dead_code)]
pub(crate) enum AttributeDetail<'a> {
    None,
    Value { class: &'a str, value: &'a str },
}

// Keep a null IOException message distinct from the literal string "null".
pub(crate) fn io_wrapper(env: &mut JNIEnv, cause: &JObject, site: Site) -> HtsResult<Failure> {
    let message = env
        .call_method(cause, "getMessage", "()Ljava/lang/String;", &[])?
        .l()?;
    wrap_native_cause(env, cause, &message, GATK_EXCEPTION, site)
}
