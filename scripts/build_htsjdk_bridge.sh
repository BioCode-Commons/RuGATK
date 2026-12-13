#!/usr/bin/env bash
# Compile the format adapters against the same dependency classes as the upstream oracle.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
jar_file=${1:?pass the official GATK 4.7.0.0 local jar}
output=${2:-"$root/target/release/rugatk-htsjdk.jar"}
expected=882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365
python3 - "$jar_file" "$expected" <<'PY'
import hashlib, sys
h = hashlib.sha256()
with open(sys.argv[1], "rb") as src:
    for block in iter(lambda: src.read(1048576), b""):
        h.update(block)
if h.hexdigest() != sys.argv[2]:
    raise SystemExit("Expected the unmodified GATK 4.7.0.0 local jar")
PY
mkdir -p "$(dirname "$output")"
stage=$(mktemp -d "$(dirname "$output")/.htsjdk-build.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
mkdir "$stage/classes"
javac --release 17 -cp "$jar_file" -d "$stage/classes" "$root"/src/main/java/org/biocodecommons/rugatk/io/*.java
jar --create --file "$stage/bridge.jar" -C "$stage/classes" .
mv "$stage/bridge.jar" "$output"
