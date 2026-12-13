use super::*;

#[test]
#[ignore = "run scripts/verify_read_kernels.py with observed SAM/BAM reads and their reference FASTA"]
fn real_read_smithwaterman() {
    let directory = std::env::var_os("GATK_RS_READ_ORACLES").expect("supply real read oracles");
    let cases = std::fs::read_to_string(std::path::Path::new(&directory).join("smithwaterman.tsv"))
        .unwrap();
    let mut comparisons = 0;
    let strategies = [
        OverhangStrategy::SoftClip,
        OverhangStrategy::Ignore,
        OverhangStrategy::Indel,
        OverhangStrategy::LeadingIndel,
    ];
    for (index, line) in cases.lines().enumerate() {
        let fields: Vec<_> = line.split('\t').collect();
        assert_eq!(fields.len(), 10);
        let parameters: Vec<i32> = fields[2..6].iter().map(|s| s.parse().unwrap()).collect();
        let p = Parameters::new(parameters[0], parameters[1], parameters[2], parameters[3]);
        let reference = fields[0].as_bytes();
        let read = fields[1].as_bytes();
        for (strategy, expected) in strategies.into_iter().zip(&fields[6..]) {
            let alignment = align(reference, read, p, strategy).unwrap();
            let endpoint = score(reference, read, p, strategy).unwrap();
            let actual = format!(
                "{},{},{}",
                alignment.cigar_string(),
                alignment.alignment_offset,
                endpoint
            );
            assert_eq!(actual, *expected, "case {index}, {strategy:?}");
            comparisons += 1;
        }
    }
    assert!(comparisons > 0);
    eprintln!("{comparisons} GATK CIGAR/offset/score triples compared");
}
