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
    // Select an observed simple deletion from the supplied GIAB excerpt.
    // Start within its REF span, then select its anchor with a disjoint interval.
    if vcf.extension().and_then(|s| s.to_str()) == Some("vcf") {
        let text = fs::read_to_string(&vcf).unwrap();
        let deletion = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .find_map(|line| {
                let c: Vec<_> = line.split('\t').collect();
                if c[0] != "20" || c[3].len() <= 1 || c[4].len() != 1 || !c[3].starts_with(c[4]) {
                    return None;
                }
                Some((c[1].parse::<i32>().unwrap(), c[3].len() as i32))
            })
            .expect("HG001 validation interval must contain a measured simple deletion");
        let (pos, len) = deletion;
        let inside = format!("20:{}-{}", pos + 1, pos + len);
        let anchor = format!("20:{pos}");
        let later = format!("20:{}-{}", pos + len + 10, pos + len + 10 + len);
        support::compare(
            &dir,
            "FastaAlternateReferenceMaker",
            &["-V", path, "-L", &inside],
            "starts-in-deletion",
        );
        support::compare(
            &dir,
            "FastaAlternateReferenceMaker",
            &["-V", path, "-L", &anchor, "-L", &later],
            "ends-at-deletion-anchor",
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
