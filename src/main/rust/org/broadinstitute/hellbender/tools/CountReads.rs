//! Rust translation of tools/CountReads.java, GATK 4.7.0.0.

fn apply(_read_length: usize) -> u64 {
    1
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_walker::run(args, apply)
}
