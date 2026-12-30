use gatk_rs::{ps_kmer_utils::readKmerFilter, sv_kmer_short::SVKmerShort, sv_kmerizer::SVKmerizer};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let result = (|| -> Result<(), Box<dyn std::error::Error>> {
        let filter = readKmerFilter(&args[1]).map_err(|e| e.to_string())?;
        println!(
            "K\t{}\nMASK\t{}\nFPP_BITS\t{:x}",
            filter.kmerSize(),
            filter.getMask().getLong(),
            filter.getFalsePositiveProbability().to_bits()
        );
        for value in std::fs::read_to_string(&args[2])?.lines() {
            if value.len() != filter.kmerSize() as usize {
                continue;
            }
            let raw = SVKmerizer::toKmer(value.as_bytes(), SVKmerShort::new(filter.kmerSize())?)?;
            println!(
                "QUERY\t{}\t{}",
                value,
                filter.contains(raw).map_err(|e| e.to_string())?
            );
        }
        Ok(())
    })();
    if let Err(e) = result {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
