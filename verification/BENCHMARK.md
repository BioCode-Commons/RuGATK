# Command timings on Sphere

The upstream GATK 4.7.0.0 Python launcher and the RuGATK Python launcher ran on Sphere worker w1, using an AMD EPYC 9634, four pinned logical CPUs and Temurin 17.0.21.1+2 on x86-64 Linux. Each measurement starts a new process with a warm filesystem cache. Wall time includes the launcher, JVM startup when used, input decoding, Rust or Java command processing, and writing the output file. The default RuGATK reader also hashes the upstream jar once per process.

Each command and input pair received one warm-up per implementation and six timed runs per implementation. The first implementation alternated between trials. Every invocation had to reproduce the same stdout and output file SHA-256 as upstream. The alternative backend has its own paired upstream timings. The two observed BAMs contain 5,818 and 576,085 sequenced records, respectively. The chromosome 20 HG001 GIAB VCF contains 82,640 variant records.

## Reproduce on Sphere

Use Python 3.11 or later and the tools described in [real data and verification](README.md). From the RuGATK checkout on the test server, set `GATK_DIST` to the unpacked official distribution and run:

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
