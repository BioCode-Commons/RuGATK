#!/usr/bin/env bash
# Extract the original third-party dependencies from the pinned local release.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
jar_file=${1:?pass the official GATK 4.7.0.0 local jar}
output=${2:-"$root/target/release/rugatk-htsjdk.jar"}
mkdir -p "$(dirname "$output")"
stage=$(mktemp -d "$(dirname "$output")/.htsjdk-build.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
python3 "$root/scripts/extract_commons_math.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_list_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_reference_htsjdk.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_header_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_cloud_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_cloud_dependencies.py" "$jar_file" "$stage" --guava-only
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --additional-tools
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --genomicsdb-import
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --learn-read-orientation-model
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --haplotype-caller
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --add-flow-snv-quality
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --flow-pair-hmm-align
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --genotype-gvcfs
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --reblock-gvcf
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --get-pileup-summaries
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --calculate-contamination
python3 "$root/scripts/extract_variant_usage.py" "$jar_file" "$stage" --get-normal-artifact-data
python3 "$root/scripts/extract_picard_scatter.py" "$jar_file" "$stage"
mv "$stage/rugatk-picard-scatter.jar" "$(dirname "$output")/"
mv "$stage/rugatk-additional-tool-usage.jar" "$(dirname "$output")/"
python3 "$root/scripts/extract_opencsv.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_read_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_graph_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_smithwaterman_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_pairhmm_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_fastutil_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_genomicsdb_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_cram_stream_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_picard_dependencies.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_feature_dependencies.py" "$jar_file" "$stage"
# Preserve the historical output filename for callers that use it to locate the JARs.
cp "$stage/rugatk-reference-htsjdk.jar" "$stage/bridge.jar"
mv "$stage/rugatk-reference-htsjdk.jar" "$(dirname "$output")/"
mv "$stage/rugatk-gatk-4.7.0.0-commons-math3-3.5.jar" "$(dirname "$output")/"
mv "$stage/rugatk-header-dependencies.jar" "$stage/rugatk-variant-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-cloud-dependencies.jar" "$(dirname "$output")/"
mv "$stage/rugatk-guava.jar" "$(dirname "$output")/"
mv "$stage/rugatk-opencsv.jar" "$stage/rugatk-opencsv-reader.jar" "$(dirname "$output")/"
mv "$stage/rugatk-read-dependencies.jar" "$(dirname "$output")/"
mv "$stage/rugatk-commons-collections-list.jar" "$(dirname "$output")/"
mv "$stage/rugatk-jgrapht.jar" "$(dirname "$output")/"
mv "$stage/rugatk-smithwaterman-dependencies.jar" "$(dirname "$output")/"
mv "$stage/rugatk-pairhmm-dependencies.jar" "$(dirname "$output")/"
mv "$stage/rugatk-fastutil-dependencies.jar" "$(dirname "$output")/"
mv "$stage/rugatk-get-pileup-summaries-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-calculate-contamination-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-get-normal-artifact-data-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-learn-read-orientation-model-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-haplotype-caller-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-add-flow-snv-quality-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-flow-pair-hmm-align-usage.jar" "$(dirname "$output")/"
mv "$stage/rugatk-reblock-gvcf-usage.jar" "$stage/rugatk-genotype-gvcfs-usage.jar" "$stage/rugatk-genomicsdb-usage.jar" "$stage/rugatk-genomicsdb.jar" "$(dirname "$output")/"
cp "$root/src/main/rust/bridge/picard-tools.list" "$(dirname "$output")/"
mv "$stage/rugatk-cram-stream.jar" "$(dirname "$output")/"
mv "$stage/rugatk-picard.jar" "$(dirname "$output")/"
mv "$stage/rugatk-feature-index.jar" "$(dirname "$output")/"
mv "$stage/bridge.jar" "$output"
