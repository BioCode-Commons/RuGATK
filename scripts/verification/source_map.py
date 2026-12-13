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
    rows.writerow(["rust", "upstream_java", "upstream_git_blob"])
    for path in sorted((ROOT / "src/main/rust/org").rglob("*.rs")):
        native = path.relative_to(ROOT).as_posix()
        original = native.replace("/rust/", "/java/", 1).removesuffix(".rs") + ".java"
        if original not in objects:
            raise SystemExit(f"missing an upstream source mapping for {native}")
        rows.writerow([native, original, objects[original]])

if __name__ == "__main__":
    main()
