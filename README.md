# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). The compatibility path runs ported algorithms in Rust and uses the original HTSJDK 5.0.0 under Java 17 for decoding. This independent project retains Broad Institute's license.

## Current coverage

| Rust command or library | Implemented scope |
| --- | --- |
| CountReads, CountBases, FlagStat, GetSampleName | Local alignments, count and flag summaries, read-group sample extraction. Read walkers accept matching sequence dictionaries for multiple inputs. |
| CountVariants, VariantsToTable | Local VCF 4.0–4.2 and BGZF, observed site and genotype fields, multi-allelic output, molten output, literal intervals. |
| FastaReferenceMaker, FastaAlternateReferenceMaker | Indexed local references, selected intervals, substitutions, simple indels, SNP masks, sample IUPAC, uncompressed FASTA with sequence index and dictionary. |
| Log10PairHMM | Single read/haplotype scoring in EXACT and ORIGINAL modes with both tristate settings. The strict library entry point accepts JDK elementary math through JNI. |
| SmithWatermanJavaAligner | Scalar alignment, four scoring presets, four overhang strategies, CIGAR, signed offset and score. |
| GenotypeAlleleCounts, GenotypeIndexCalculator | Genotype enumeration, rank and count operations. Recorded real-data coverage includes diploid GT and PL entries. |

The official release lists 312 commands. Eight have partial Rust implementations. Picard supplies 121 external commands. HaplotypeCaller, Mutect2, GenotypeGVCFs and the rest of the GATK pipelines still require upstream execution. Global argument compatibility, failure paths and complete program equivalence remain open.

An opt-in HaplotypeCaller integration runs the Rust Smith–Waterman kernel inside the original Java caller. Its complete VCF and gVCF outputs matched upstream on the tested NA12878 interval. Both runs performed 1,307 Rust alignments apiece. Assembly, PairHMM and genotyping in this configuration use the upstream implementation. [Build and run the hybrid caller](integrations/smithwaterman-jni/README.md)

## Run

Use JDK 17 and a Rust toolchain on the test server. Set `GATK_LOCAL_JAR` to the absolute path of the local jar in the official [release archive](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).

```bash
cargo build --release --locked
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk CountReads -I observed.bam
target/release/gatk-rs --list
```

The `gatk` entry point retains the upstream Python interface. Its default executes upstream GATK. `RUGATK_BACKEND=rust` selects the Rust executable and reports unsupported tools or options. Calling that binary directly selects the same Rust implementation. Its default I/O backend is HTSJDK. Set `RUGATK_IO=alternative` to explicitly select noodles for SAM/BAM, samtools/HTSlib for CRAM, and the independent VCF and reference readers. The JDK math library interface is built with `cargo build --release --locked --features jdk-math`.

## Validation and source correspondence

Rust sources preserve the upstream package directories and class names. The [source map](verification/source-map.tsv) gives Git blob identities for the corresponding Java files and identifies new adapters. Integration tests mirror the upstream test layout. These mappings support future formal verification.

[Real-data comparisons and reproduction](verification/README.md) · [Runtime dependencies](verification/DEPENDENCIES.md) · [All commands](verification/tools.tsv) · [Sphere timing results](verification/BENCHMARK.md)
