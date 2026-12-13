#!/usr/bin/env python3
"""Build the Rust/Java source mapping against an exact GATK Git commit."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

PIN = "0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8"
ROOT = Path(__file__).resolve().parents[2]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path, help="local Git checkout of broadinstitute/gatk")
    opts = parser.parse_args()
    tree = subprocess.check_output(
        ["git", "-C", opts.upstream, "ls-tree", "-r", PIN, "--", "src/main/java"], text=True
    )
    objects = {}
    for row in tree.splitlines():
        metadata, path = row.split("\t")
        objects[path] = metadata.split()[-1]
    rows = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    rows.writerow(["rust", "upstream_source", "upstream_git_blob", "relationship"])
    external = {
        "JdkMath.rs": ("java.lang.Math", "JNI adapter for elementary functions"),
        "FdLibmLog10.rs": ("https://netlib.org/fdlibm/", "platform-specific elementary function"),
    }
    for path in sorted((ROOT / "src/main/rust/org").rglob("*.rs")):
        native = path.relative_to(ROOT).as_posix()
        original = native.replace("/rust/", "/java/", 1).removesuffix(".rs") + ".java"
        if path.name in external:
            source, kind = external[path.name]
            rows.writerow([native, source, "", kind])
            continue
        if original not in objects:
            raise SystemExit(f"missing an upstream source mapping for {native}")
        rows.writerow([native, original, objects[original], "corresponding class or subsystem (partial)"])
    for pattern in ["src/main/rust/bridge/*.rs", "src/main/java/org/biocodecommons/rugatk/io/*.java"]:
        for path in sorted(ROOT.glob(pattern)):
            rows.writerow([path.relative_to(ROOT).as_posix(), "HTSJDK 5.0.0", "", "compatibility adapter"])
    sw = "org/broadinstitute/hellbender/utils/smithwaterman/"
    upstream = "src/main/java/" + sw + "SmithWatermanJavaAligner.java"
    for filename in ["src/main/java/" + sw + "SmithWatermanJavaAligner.java",
                     "src/main/rust/" + sw + "SmithWatermanJni.rs"]:
        adapter = Path("integrations/smithwaterman-jni") / filename
        if not (ROOT / adapter).is_file():
            raise SystemExit(f"missing Smith-Waterman adapter: {adapter}")
        rows.writerow([adapter.as_posix(), upstream, objects[upstream], "optional hybrid caller JNI adapter"])

if __name__ == "__main__":
    main()
