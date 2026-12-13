//! Compare FASTA, FAI and dictionary after applying GIAB HG001 calls to GRCh37.
#[path = "FastaTestSupport.rs"]
mod support;
use std::{env, fs, path::PathBuf};

#[test]
#[ignore = "requires GATK_JAR, GATK_REAL_VCF and the measured chr20 reference"]
fn compare_hg001_reference_substitutions() {
    let dir = support::temp_dir("alternate");
    let source =
        PathBuf::from(env::var_os("GATK_REAL_VCF").expect("provide the observed HG001 VCF"));
    let vcf = dir.join(source.file_name().unwrap());
    fs::copy(&source, &vcf).unwrap();
    let index = support::java()
        .arg("IndexFeatureFile")
        .arg("-I")
        .arg(&vcf)
        .output()
        .unwrap();
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );
    let path = vcf.to_str().unwrap();
    let common = ["-V", path, "-L", "20:10000000-10100000"];
    for (label, extra) in [
        ("alt", vec![]),
        ("iupac", vec!["--use-iupac-sample", "HG001"]),
        ("mask", vec!["--snp-mask", path]),
        (
            "mask-priority",
            vec!["--snp-mask", path, "--snp-mask-priority"],
        ),
    ] {
        let mut options = common.to_vec();
        options.extend(extra);
        support::compare(&dir, "FastaAlternateReferenceMaker", &options, label);
    }
    fs::remove_dir_all(dir).unwrap();
}
