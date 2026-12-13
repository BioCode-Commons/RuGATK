use super::*;

fn decode_phred_hex(hex: &str) -> Vec<u8> {
    hex.as_bytes()
        .chunks_exact(2)
        .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
        .collect()
}

#[test]
#[ignore = "run scripts/verify_read_kernels.py with observed SAM/BAM reads and their reference FASTA"]
fn real_read_pairhmm() {
    let directory = std::env::var_os("GATK_RS_READ_ORACLES").expect("supply real read oracles");
    let cases =
        std::fs::read_to_string(std::path::Path::new(&directory).join("pairhmm.tsv")).unwrap();
    let mut comparisons = 0;
    let mut max_error: f64 = 0.0;
    let mut mismatches = [0; 4];
    for (index, line) in cases
        .lines()
        .filter(|line| !line.starts_with('#'))
        .enumerate()
    {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 10);
        let q: Vec<_> = columns[2..6].iter().map(|s| decode_phred_hex(s)).collect();
        let quality = Qualities {
            base: &q[0],
            insertion: &q[1],
            deletion: &q[2],
            gap_continuation: &q[3],
        };
        let modes = [
            (Log10Mode::Exact, true),
            (Log10Mode::Exact, false),
            (Log10Mode::Original, true),
            (Log10Mode::Original, false),
        ];
        for (j, (mode, correction)) in modes.into_iter().enumerate() {
            let rust = log10_likelihood(
                columns[0].as_bytes(),
                columns[1].as_bytes(),
                quality,
                mode,
                correction,
            )
            .unwrap();
            let java_bits = u64::from_str_radix(columns[j + 6], 16).unwrap();
            if rust.to_bits() != java_bits {
                mismatches[j] += 1;
                let java = f64::from_bits(java_bits);
                max_error = max_error.max((rust - java).abs());
                eprintln!("case {index}, {mode:?}, tristate {correction}: Rust {:016x}, GATK {java_bits:016x}", rust.to_bits());
            }
            comparisons += 1;
        }
    }
    assert!(comparisons > 0);
    eprintln!("{comparisons} GATK log10 likelihood comparisons, bit mismatches [EXACT(+/- tristate), ORIGINAL(+/- tristate)] {mismatches:?}; maximum absolute error {max_error:e}");
    assert_eq!(
        mismatches, [0; 4],
        "GATK and Rust floating-point results differ at the bit level"
    );
}
