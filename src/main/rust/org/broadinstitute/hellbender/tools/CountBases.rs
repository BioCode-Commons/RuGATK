//! Rust translation of tools/CountBases.java, GATK 4.7.0.0.

fn apply(read: &mut crate::sam_record_read::ReadData) -> crate::reference_types::HtsResult<u64> {
    Ok(read.getLength()? as u64)
}

pub fn run(args: &[String]) -> Result<(), String> {
    execute(args).map_err(|e| e.1)
}
pub(crate) fn execute(args: &[String]) -> crate::reference_types::HtsResult<()> {
    crate::read_walker::run(args, apply)
}
