#!/usr/bin/env python3
"""Compare native dispatch to the full tool list printed by the pinned GATK jar."""
import argparse
import csv
import re
import subprocess
import sys

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--gatk-jar", required=True)
    parser.add_argument("--native", required=True)
    args = parser.parse_args()
    java = [args.java, "-jar", args.gatk_jar]
    version = subprocess.check_output(java + ["--version"], stderr=subprocess.STDOUT, text=True)
    if not re.search(r"(?<![\d.])4\.7\.0\.0(?![\d.])", version):
        raise SystemExit("expected GATK 4.7.0.0")
    result = subprocess.run(java + ["--help"], text=True, capture_output=True, check=True)
    native = set(subprocess.check_output([args.native, "--list"], text=True).splitlines())
    listing = result.stdout + result.stderr
    tools = {}
    # Barclay colors command names green. Long names have no fixed-width separator.
    for name, origin in re.findall(r"(?m)^\x1b\[32m    (\w+)( \(Picard\))?", listing):
        tools[name] = "Picard" if origin else "GATK"
    if len(tools) != 312 or not native <= tools.keys():
        raise SystemExit(f"unexpected inventory: {len(tools)} tools, extra native names {native - tools.keys()}")
    rows = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    rows.writerow(["tool", "upstream", "rust_status"])
    for name in sorted(tools):
        if name in native:
            status = "partial"
        elif name == "HaplotypeCaller":
            status = "upstream caller; optional Rust Smith-Waterman kernel"
        elif tools[name] == "Picard":
            status = "upstream Picard"
        else:
            status = "pending"
        rows.writerow([name, tools[name], status])

if __name__ == "__main__":
    main()
