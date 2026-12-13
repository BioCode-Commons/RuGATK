//! Phase 3 data, expected output and projection follow VariantsToTableIntegrationTest.java.
use std::{env, fs, path::Path, process::Command};
#[path = "../../VariantTestSupport.rs"]
mod support;

#[test]
fn phase3_observed_genotype_table() {
    let input = support::phase3();
    let golden = input.with_file_name("expected.noFieldsSpecifiedWithSamples.table");
    let output = env::temp_dir().join(format!("rugatk-table-phase3-{}.tsv", std::process::id()));
    let stdout = support::invoke(
        Command::new(env!("CARGO_BIN_EXE_gatk-rs")),
        "VariantsToTable",
        &input,
        "",
        &output,
    );
    assert!(stdout.is_empty());
    assert_eq!(fs::read(&output).unwrap(), fs::read(golden).unwrap());
    fs::remove_file(output).unwrap();
}

#[test]
#[ignore = "requires GATK_REAL_VCF and GATK_JAR"]
fn compare_released_gatk_projections() {
    let input = env::var_os("GATK_REAL_VCF").expect("provide a measured VCF in GATK_REAL_VCF");
    let input = Path::new(&input);
    let selections=[
        ("default",""),
        ("site","-F CHROM -F POS -F REF -F ALT -F QUAL -F FILTER -F TYPE -F EVENTLENGTH -F MULTI-ALLELIC"),
        ("genotype","-F CHROM -F POS -GF GT -GF GQ -GF DP -GF AD -GF PL --show-filtered"),
        ("split","-F CHROM -F POS -F ALT -F TYPE -F TRANSITION -F AC -F AF -GF GT --split-multi-allelic"),
        ("molten","-F CHROM -F POS -F ALT -GF GT --split-multi-allelic --moltenize"),
    ];
    for (name, flags) in selections {
        support::compare("VariantsToTable", input, flags, name);
    }
}

#[test]
#[ignore = "requires GATK_JAR"]
fn compare_phase3_bgzf_overlapping_deletion() {
    let bgzf = support::phase3().with_extension("vcf.gz");
    support::compare(
        "VariantsToTable",
        &bgzf,
        "-L 20:10000055 -L 20:10000056 -F CHROM -F POS -F REF -F ALT -GF GT",
        "bgzf-table-interval",
    );
}

#[test]
fn failed_projection_preserves_existing_real_table() {
    let input = support::phase3();
    let expected =
        fs::read(input.with_file_name("expected.noFieldsSpecifiedWithSamples.table")).unwrap();
    let dir = env::temp_dir().join(format!("rugatk-output-integrity-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let output = dir.join("table.tsv");
    fs::write(&output, &expected).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(["VariantsToTable", "-V"])
        .arg(&input)
        .args(["-F", "UNDECLARED_FIELD", "--error-if-missing-data", "-O"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert_eq!(fs::read(&output).unwrap(), expected);
    fs::remove_dir_all(dir).unwrap();
}
