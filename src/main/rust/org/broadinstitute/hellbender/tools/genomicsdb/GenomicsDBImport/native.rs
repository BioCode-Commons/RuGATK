//! Rust imports into a local GenomicsDB workspace.
use rugatk_genomicsdb::loader::vcf2tiledb::ImportPlan as Plan;
#[path = "native/metadata.rs"]
pub mod metadata;
#[path = "native/streams.rs"]
mod streams;
