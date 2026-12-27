//! CustomBooleanConverter.java. Only the annotated OWNER field uses
//! Boolean.parseBoolean(input.trim()). Plain boolean fields use an editor.
use rupicard_jdk::java::lang::j_str::JStr;

pub(crate) struct CustomBooleanConverter;

impl CustomBooleanConverter {
    pub(crate) fn convert(input: &JStr) -> bool {
        input.trim().equalsIgnoreCase(Some(&JStr::from("true"))) == Some(true)
    }
}
