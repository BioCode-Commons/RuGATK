//! Compare all three reference writer artifacts on measured GRCh37 chr20 bases.
#[path = "FastaTestSupport.rs"]
mod support;
#[test]
#[ignore = "requires GATK_JAR and the measured chr20 reference"]
fn compare_chr20_reference_intervals() {
    let dir = support::temp_dir("reference");
    for (label, options) in [
        ("region", vec!["-L", "20:10000000-10100000"]),
        (
            "merge",
            vec![
                "--line-width",
                "7",
                "-L",
                "20:10000020-10000030",
                "-L",
                "20:10000010-10000019",
                "-L",
                "20:10000012-10000017",
                "-L",
                "20:10000040",
            ],
        ),
        ("short", vec!["-L", "20:10000054", "--line-width", "1"]),
    ] {
        support::compare(&dir, "FastaReferenceMaker", &options, label);
    }
    std::fs::remove_dir_all(dir).unwrap();
}
