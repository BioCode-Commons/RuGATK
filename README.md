# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). Rust sources follow the upstream package directories and class names. The partial Rust commands for local files are CountReads, CountBases, FlagStat, GetSampleName, CountVariants, VariantsToTable, FastaReferenceMaker and FastaAlternateReferenceMaker.

## Build and run

Use a Rust toolchain and JDK 17. Set `GATK_LOCAL_JAR` to the absolute path of the official local jar from the [GATK release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).

```sh
cargo build --release --locked
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk CountReads -I reads.bam
target/release/gatk-rs --list
```

The Python launcher defaults to upstream GATK. Selecting Rust runs the ported command with the original HTSJDK 5.0.0 decoder under Java 17. Set `RUGATK_IO=alternative` for the independent Rust readers, with samtools required for CRAM.

The Rust library provides scalar PairHMM, Smith–Waterman and genotype indexing. The optional `jdk-math` feature exposes the JDK-backed math interface. An optional JNI integration runs Rust Smith–Waterman inside the upstream HaplotypeCaller. [Hybrid caller usage](integrations/smithwaterman-jni/README.md)
