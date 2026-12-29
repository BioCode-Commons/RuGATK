//! ReferenceWalker traversal with HTSJDK FASTA input, output, index and dictionary.
#[path = "FastaReferenceMaker/native.rs"]
pub(crate) mod jvm_free;
pub use jvm_free::{run, run_cli, run_os};
