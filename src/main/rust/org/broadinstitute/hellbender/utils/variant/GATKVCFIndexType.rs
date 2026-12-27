//! Tribble indexing strategies, in the declaration order of GATKVCFIndexType.java.
#![allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GATKVCFIndexType {
    DYNAMIC_SEEK,
    DYNAMIC_SIZE,
    LINEAR,
    INTERVAL,
}
