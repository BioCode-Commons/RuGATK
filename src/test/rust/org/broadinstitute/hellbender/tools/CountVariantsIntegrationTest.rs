//! The bundled 1000 Genomes Phase 3 excerpt contains three observed sites on chr20.
use std::{env, fs, path::Path, process::Command};
#[path = "VariantTestSupport.rs"]
mod support;

#[test]
fn phase3_site_count() {
    let output = env::temp_dir().join(format!("rugatk-count-phase3-{}.txt", std::process::id()));
    let plain = support::phase3();
    let bgzf = plain.with_extension("vcf.gz");
    // The deletion at 20:10000054 spans 5 reference bases.
    let cases = [
        (&plain, "", 3),
        (&bgzf, "", 3),
        (&bgzf, "-L 20:10000055 -L 20:10000057", 1),
        (&bgzf, "-L 20:10000055 -L 20:10000117", 2),
        (&bgzf, "-L 20:10000054+", 3),
    ];
    for (input, flags, expected) in cases {
        let stdout = support::invoke(
            Command::new(env!("CARGO_BIN_EXE_gatk-rs")),
            "CountVariants",
            input,
            flags,
            &output,
        );
        assert_eq!(stdout, format!("Tool returned:\n{expected}\n").as_bytes());
        assert_eq!(fs::read(&output).unwrap(), expected.to_string().as_bytes());
    }
    fs::remove_file(output).unwrap();
}

#[test]
#[ignore = "requires GATK_REAL_VCF and GATK_JAR"]
fn compare_released_gatk_on_observed_sites() {
    let input = env::var_os("GATK_REAL_VCF").expect("provide a measured VCF in GATK_REAL_VCF");
    support::compare("CountVariants", Path::new(&input), "", "real-count");
}

#[test]
#[ignore = "requires GATK_JAR"]
fn compare_phase3_bgzf_intervals() {
    let bgzf = support::phase3().with_extension("vcf.gz");
    for (label, flags) in [
        ("bgzf-all", ""),
        ("bgzf-duplicate-overlap", "-L 20:10000055 -L 20:10000057"),
        ("bgzf-interval-union", "-L 20:10000055 -L 20:10000117"),
    ] {
        support::compare("CountVariants", &bgzf, flags, label);
    }
}
