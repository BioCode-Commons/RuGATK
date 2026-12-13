# Command timings on Sphere

The upstream GATK 4.7.0.0 Python launcher and the RuGATK Python launcher ran on Sphere worker w1, using an AMD EPYC 9634, four pinned logical CPUs and Temurin 17.0.21.1+2 on x86-64 Linux. Each measurement starts a new process with a warm filesystem cache. Wall time includes the launcher, JVM startup when used, input decoding, Rust or Java command processing, and writing the output file. The default RuGATK reader also hashes the upstream jar once per process.

Each command and input pair received one warm-up per implementation and six timed runs per implementation. The first implementation alternated between trials. Every invocation had to reproduce the same stdout and output file SHA-256 as upstream. The alternative backend has its own paired upstream timings. The two observed BAMs contain 5,818 and 576,085 sequenced records, respectively. The chromosome 20 HG001 GIAB VCF contains 82,640 variant records.

## Measured wall time

Medians in seconds. Each ratio is the paired upstream median divided by the RuGATK median. A ratio below 1 means RuGATK took longer for that input.

| Command and observed input | Upstream | RuGATK with HTSJDK | Ratio | Upstream | RuGATK alternative | Ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CountReads on `NA12878.100kb.bam` | 2.129 | 0.906 | 2.35× | 2.142 | 0.056 | 38.36× |
| CountReads on `NA12878.10Mb.bam` | 3.900 | 3.874 | 1.01× | 3.882 | 1.953 | 1.99× |
| FlagStat on `NA12878.10Mb.bam` | 3.959 | 3.891 | 1.02× | 3.961 | 1.953 | 2.03× |
| CountVariants on `HG001.chr20.vcf` | 2.900 | 3.235 | 0.90× | 2.940 | 0.165 | 17.81× |
| VariantsToTable on `HG001.chr20.vcf` | 3.622 | 3.236 | 1.12× | 3.657 | 0.204 | 17.94× |

In the same-HTSJDK comparison, CountReads on the 100 kb BAM took less than half the upstream wall time. The two 10 Mb BAM commands were close to upstream, and CountVariants on the whole-chromosome VCF took longer with RuGATK. These timings describe the five inputs and options above.

The build used the CLI, adapters and lockfile recorded in [the compatibility batch](https://github.com/BioCode-Commons/RuGATK/commit/e1e0ad5abe172127cc611a6a5d42dafc3049416b). Both reports include the binary digest, jar digest, per-run nanoseconds and input/output hashes. [HTSJDK observations](benchmark-htsjdk.json) · [Alternative observations](benchmark-alternative.json)

## Reproduce on Sphere

Use Python 3.11 or later and the tools described in [real data and verification](README.md). From the RuGATK checkout on the test server, set `GATK_DIST` to the unpacked official distribution and run the following commands.

```bash
scripts/benchmark/fetch_inputs.sh "$PWD/benchmark-data"
export GATK_LOCAL_JAR="$GATK_DIST/gatk-package-4.7.0.0-local.jar"
cargo build --locked --release
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
for mode in htsjdk alternative; do
  python3 scripts/benchmark/cli.py \
    --data "$PWD/benchmark-data" --io-backend "$mode" \
    --gatk-launcher "$GATK_DIST/gatk" --gatk-jar "$GATK_LOCAL_JAR" \
    --rust-launcher ./gatk --native target/release/gatk-rs \
    --bridge-jar target/release/rugatk-htsjdk.jar --out "benchmark-$mode.json"
done
```
