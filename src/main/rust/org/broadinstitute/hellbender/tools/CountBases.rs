//! Rust translation of tools/CountBases.java, GATK 4.7.0.0.

fn apply(read_length: usize) -> u64 {
    read_length as u64
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_walker::run(args, apply)
}
