//! Rust translation of tools/CountReads.java, GATK 4.7.0.0.

fn apply(_: &mut crate::sam_record_read::ReadData) -> crate::reference_types::HtsResult<u64> {
    Ok(1)
}

pub fn run(args: &[String]) -> Result<(), String> {
    execute(args).map_err(|e| e.1)
}
pub(crate) fn execute(args: &[String]) -> crate::reference_types::HtsResult<()> {
    crate::read_walker::run(args, apply)
}
