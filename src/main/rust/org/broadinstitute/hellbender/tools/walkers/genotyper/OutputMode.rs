//! Output modes in GATK declaration order.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputMode {
    EMIT_VARIANTS_ONLY,
    EMIT_ALL_CONFIDENT_SITES,
    EMIT_ALL_ACTIVE_SITES,
}
