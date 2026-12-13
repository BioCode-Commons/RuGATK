# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). This independent project retains Broad Institute's license and the original Python launcher.

## First porting batch

Rust implements selected operations of CountReads, CountBases, FlagStat, GetSampleName, CountVariants, VariantsToTable, FastaReferenceMaker and FastaAlternateReferenceMaker. Source and test package paths mirror upstream, with Java files mapped to their Rust counterparts. The engine adapters cover a subset of upstream options. Whole-toolkit equivalence and formal verification are open.

On Sphere Linux x86-64, the eight command suites passed differential checks on observed NA12878 alignments and GIAB HG001 benchmark calls. This first batch uses noodles for SAM/BAM and samtools for CRAM. Rust's scalar Smith–Waterman matched all 92,720 CIGAR, offset and score comparisons. The first native PairHMM run differed from GATK in 45 of 23,180 binary64 results. The test requires matching bits.

## Running a native tool

```bash
cargo build --release --locked
RUGATK_BACKEND=rust python3 gatk CountReads -I observed.bam
```

`target/release/gatk-rs --list` lists the native commands. The Python launcher defaults to upstream mode and accepts the original GATK local jar through `GATK_LOCAL_JAR`. See [source mapping](verification/source-map.tsv) for the upstream files used by this batch.
