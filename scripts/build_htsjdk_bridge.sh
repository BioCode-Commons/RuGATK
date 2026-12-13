#!/usr/bin/env bash
# Compile the format adapters against the same dependency classes as the upstream oracle.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
jar_file=${1:?pass the official GATK 4.7.0.0 local jar}
output=${2:-"$root/target/release/rugatk-htsjdk.jar"}
mkdir -p "$(dirname "$output")"
stage=$(mktemp -d "$(dirname "$output")/.htsjdk-build.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
python3 "$root/scripts/extract_commons_math.py" "$jar_file" "$stage"
python3 "$root/scripts/extract_reference_htsjdk.py" "$jar_file" "$stage"
mkdir "$stage/classes"
javac --release 17 -cp "$jar_file" -d "$stage/classes" "$root"/src/main/java/org/biocodecommons/rugatk/io/*.java
jar --create --file "$stage/bridge.jar" -C "$stage/classes" .
mv "$stage/rugatk-reference-htsjdk.jar" "$(dirname "$output")/rugatk-reference-htsjdk.jar"
mv "$stage/rugatk-gatk-4.7.0.0-commons-math3-3.5.jar" "$(dirname "$output")/"
mv "$stage/bridge.jar" "$output"
