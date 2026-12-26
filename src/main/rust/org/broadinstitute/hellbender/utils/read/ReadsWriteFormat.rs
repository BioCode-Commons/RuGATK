//! Cardinality of the Spark alignment output.
#[derive(Clone, Copy, Eq, PartialEq)]
pub(crate) enum ReadsWriteFormat {
    SINGLE,
    SHARDED,
}
