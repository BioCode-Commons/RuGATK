//! Simple indel, SNP, SNP mask and sample-IUPAC rules of FastaAlternateReferenceMaker.
#[path = "FastaAlternateReferenceMaker/native.rs"]
mod jvm_free;
pub use jvm_free::{run, run_cli, run_os};
