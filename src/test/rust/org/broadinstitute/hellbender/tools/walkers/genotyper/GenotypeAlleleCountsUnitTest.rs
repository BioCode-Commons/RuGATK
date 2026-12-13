use gatk_rs::{
    genotype_allele_counts::GenotypeAlleleCounts,
    genotype_index_calculator::{allele_counts_to_index, alleles_to_index, genotype_count},
};
use std::{
    cmp::Ordering,
    env, fs,
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

fn csv<T: std::str::FromStr>(s: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    if s.is_empty() {
        return vec![];
    }
    s.split(',').map(|v| v.parse().unwrap()).collect()
}

fn check(fields: &[&str]) {
    let [kind, key, alleles, gt, pls, target, pl, count, index, ploidy, distinct, unphased, ranks, copies, pairs, absent, expanded, log_count, hash, equal_next, order, min, max, ranked, weighted_sum] =
        fields
    else {
        panic!("unexpected Java oracle row: {fields:?}");
    };
    let labels: Vec<_> = alleles.split(',').collect();
    let calls: Vec<u32> = csv(gt);
    let target: u32 = target.parse().unwrap();
    let p = u32::try_from(calls.len()).unwrap();
    let n = u32::try_from(labels.len()).unwrap();
    if *kind == "GT" {
        assert_eq!(alleles_to_index(&calls).unwrap(), target, "{key}");
    } else {
        assert_eq!(*kind, "PL");
    }
    assert_eq!(genotype_count(p, n).unwrap().to_string(), *count, "{key}");
    let from_iter = GenotypeAlleleCounts::iterable(p, n)
        .unwrap()
        .nth(target as usize)
        .unwrap();
    let mut g = GenotypeAlleleCounts::first(p);
    g.increase_by(target);
    assert_eq!(g, from_iter, "{key}");
    assert_eq!(g.index().to_string(), *index, "{key}");
    assert_eq!(g.ploidy().to_string(), *ploidy, "{key}");
    assert_eq!(g.distinct_allele_count().to_string(), *distinct, "{key}");
    assert_eq!(g.to_unphased_genotype_string(), *unphased, "{key}");
    let mut observed_pairs = Vec::new();
    g.for_each_allele_index_and_count(|a, c| observed_pairs.push(format!("{a}:{c}")));
    assert_eq!(observed_pairs.join(","), *pairs, "{key}");
    for (rank, &(a, c)) in g.allele_counts().iter().enumerate() {
        assert_eq!(g.allele_index_at(rank), Some(a), "{key}");
        assert_eq!(g.allele_count_at(rank), Some(c), "{key}");
    }
    let mut missing = Vec::new();
    g.for_each_absent_allele_index(n, |a| missing.push(a))
        .unwrap();
    assert_eq!(missing, csv::<u32>(absent), "{key}");
    let java_ranks: Vec<i64> = csv(ranks);
    let java_copies: Vec<u32> = csv(copies);
    for a in 0..n {
        assert_eq!(g.allele_rank_for(a), java_ranks[a as usize], "{key}");
        assert_eq!(g.contains_allele(a), java_ranks[a as usize] >= 0, "{key}");
        assert_eq!(g.allele_count_for(a), java_copies[a as usize], "{key}");
    }
    let names: Vec<_> = g
        .as_allele_list(&labels)
        .unwrap()
        .into_iter()
        .copied()
        .collect();
    assert_eq!(names.join(","), *expanded, "{key}");
    assert_eq!(
        g.log10_combination_count().to_bits(),
        u64::from_str_radix(log_count, 16).unwrap(),
        "raw log10 combination-count bits at {key}, index {target}"
    );
    let weighted = g.sum_over_allele_indices_and_counts(|a, c| f64::from(a) * f64::from(c));
    assert_eq!(
        weighted.to_bits(),
        u64::from_str_radix(weighted_sum, 16).unwrap(),
        "raw allele-count sum bits at {key}, index {target}"
    );
    assert_eq!(g.java_hash_code().to_string(), *hash, "{key}");
    let mut immutable = GenotypeAlleleCounts::first(p);
    for _ in 0..target {
        immutable = immutable.next_genotype();
    }
    assert_eq!((g == immutable).to_string(), *equal_next, "{key}");
    assert_eq!(g.compare_to(&immutable), Ordering::Equal, "{key}");
    assert_eq!(*order, "0", "{key}");
    assert_eq!(g.minimum_allele_index().unwrap().to_string(), *min, "{key}");
    assert_eq!(g.maximum_allele_index().unwrap().to_string(), *max, "{key}");
    assert_eq!(
        allele_counts_to_index(g.allele_counts())
            .unwrap()
            .to_string(),
        *ranked,
        "{key}"
    );
    if *pls != "." {
        assert_eq!(
            csv::<i32>(pls)[g.index() as usize].to_string(),
            *pl,
            "{key}"
        );
    }
}

#[test]
#[ignore = "requires a measured GIAB HG001 VCF excerpt and the GATK 4.7.0.0 jar"]
fn real_genotype_allele_counts() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let giab =
        env::var_os("GATK_REAL_VCF").expect("set GATK_REAL_VCF to the GIAB HG001 VCF excerpt");
    let phase3 = root.join("src/test/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable/VCFWithGenotypes_1000G.phase3.snippet.vcf");
    let java = PathBuf::from(env::var_os("JAVA").unwrap_or_else(|| "java".into()));
    let javac = java.with_file_name("javac");
    let jar = PathBuf::from(env::var_os("GATK_JAR").expect("set GATK_JAR"));
    let dir = env::temp_dir().join(format!("rugatk-genotype-oracle-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let source = root.join("src/test/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAlleleCountsOracle.java");
    assert!(Command::new(javac)
        .arg("-cp")
        .arg(&jar)
        .arg("-d")
        .arg(&dir)
        .arg(source)
        .status()
        .unwrap()
        .success());
    let mut child = Command::new(java)
        .arg("-cp")
        .arg(env::join_paths([&dir, &jar]).unwrap())
        .arg("org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeAlleleCountsOracle")
        .arg(giab)
        .arg(phase3)
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut calls = 0u64;
    let mut slots = 0u64;
    for line in BufReader::new(child.stdout.take().unwrap()).lines() {
        let line = line.unwrap();
        let fields: Vec<_> = line.split('\t').collect();
        check(&fields);
        if fields[0] == "GT" {
            calls += 1;
        } else {
            slots += 1;
        }
    }
    assert!(child.wait().unwrap().success());
    fs::remove_dir_all(dir).unwrap();
    assert!(
        calls > 0 && slots > 0,
        "expected measured GT calls and PL observations"
    );
    println!("{calls} GT calls and {slots} observed PL entries matched GATK");
}
