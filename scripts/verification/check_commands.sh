#!/usr/bin/env bash
# Run on the test server with the prepared observed dataset and the upstream local jar.
set -euo pipefail
: "${GATK_LOCAL_JAR:?point to the official GATK 4.7.0.0 local jar}"
: "${RUGATK_READ_TEST_DIR:?point to the directory made by fetch_real_data.sh}"
export GATK_JAR="$GATK_LOCAL_JAR"
export GATK_REAL_VCF="${GATK_REAL_VCF:-$RUGATK_READ_TEST_DIR/HG001.vcf}"
root=$(cd "$(dirname "$0")/../.." && pwd)
cd "$root"
export RUGATK_BRIDGE_JAR="${RUGATK_BRIDGE_JAR:-$root/target/release/rugatk-htsjdk.jar}"
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR" "$RUGATK_BRIDGE_JAR"
cargo build --locked --release
cargo test --locked --release \
    --test count_reads --test count_bases --test flag_stat --test get_sample_name \
    --test count_variants_integration --test variants_to_table_integration \
    --test fasta_reference_maker --test fasta_alternate_reference_maker \
    --test genotype_allele_counts -- --include-ignored --nocapture
cargo test --locked --release --lib real_htsjdk_read_records -- --ignored --nocapture
