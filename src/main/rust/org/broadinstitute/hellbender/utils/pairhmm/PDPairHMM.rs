//! Implementation selectors carried by the PD-specific caller arguments.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Implementation {
    LOGLESS_CACHING,
    AVX_LOGLESS_CACHING,
    FASTEST_AVAILABLE,
}
