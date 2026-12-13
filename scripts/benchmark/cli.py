#!/usr/bin/env python3
"""Paired CLI timings on observed NA12878 alignments and GIAB variant calls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
import tempfile
import time

def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["data", "gatk-launcher", "gatk-jar", "rust-launcher", "native", "out"]:
        p.add_argument("--" + flag, required=True, type=Path)
    p.add_argument("--io-backend", choices=["htsjdk", "alternative"], default="htsjdk")
    p.add_argument("--bridge-jar", type=Path)
    p.add_argument("--rounds", type=int, default=6)
    args = p.parse_args()
    if args.rounds < 2 or args.rounds % 2:
        p.error("--rounds must be a positive even number of at least 2")
    cpus = sorted(os.sched_getaffinity(0))[:4]
    os.sched_setaffinity(0, cpus)
    base = dict(os.environ, GATK_LOCAL_JAR=str(args.gatk_jar.resolve()), RUGATK_BIN=str(args.native.resolve()))
    if args.bridge_jar:
        base["RUGATK_BRIDGE_JAR"] = str(args.bridge_jar.resolve())
    if args.io_backend == "htsjdk" and not base.get("RUGATK_BRIDGE_JAR"):
        p.error("supply --bridge-jar for the HTSJDK compatibility benchmark")
    engines = {
        "gatk": (args.gatk_launcher, dict(base, RUGATK_BACKEND="upstream")),
        "rust": (args.rust_launcher, dict(base, RUGATK_BACKEND="rust", RUGATK_IO=args.io_backend)),
    }
    cases = [
        ("CountReads", "NA12878.100kb.bam", ["-I"], []),
        ("CountReads", "NA12878.10Mb.bam", ["-I"], []),
        ("FlagStat", "NA12878.10Mb.bam", ["-I"], []),
        ("CountVariants", "HG001.chr20.vcf", ["-V"], []),
        ("VariantsToTable", "HG001.chr20.vcf", ["-V"], ["-F", "CHROM", "-F", "POS", "-F", "REF", "-F", "ALT", "-GF", "GT"]),
    ]
    report = dict(rust_io_backend=args.io_backend, platform=platform.platform(), cpu_affinity=cpus, rounds=args.rounds,
                  java=subprocess.check_output(["java", "-version"], stderr=subprocess.STDOUT, text=True).splitlines()[0],
                  native_sha256=digest(args.native), jar_sha256=digest(args.gatk_jar),
                  timer="monotonic wall clock, Python CLI invocation through process exit",
                  cases=[])
    with tempfile.TemporaryDirectory(prefix="rugatk-timing-") as scratch:
        for tool, filename, prefix, suffix in cases:
            path = (args.data / filename).resolve()
            samples = {"gatk": [], "rust": []}
            expected = None
            # Warm page cache and both executables, then balance which engine runs first.
            for trial in range(-1, args.rounds):
                order = ["gatk", "rust"] if trial < 0 or trial % 2 == 0 else ["rust", "gatk"]
                for engine in order:
                    launcher, env = engines[engine]
                    out = Path(scratch) / f"{engine}.out"
                    out.unlink(missing_ok=True)
                    cmd = [sys.executable, launcher, tool, *prefix, path, *suffix, "-O", out]
                    start = time.perf_counter_ns()
                    run = subprocess.run(cmd, env=env, capture_output=True)
                    elapsed = time.perf_counter_ns() - start
                    if run.returncode:
                        raise RuntimeError(f"{engine} {tool} failed: {run.stderr[-2000:]!r}")
                    result = (hashlib.sha256(run.stdout).hexdigest(), digest(out))
                    if expected is None:
                        expected = result
                    if result != expected:
                        raise RuntimeError(f"output mismatch in {tool} on {filename} ({engine}, trial {trial})")
                    if trial >= 0:
                        samples[engine].append(elapsed)
            times = {name: median(values) / 1e9 for name, values in samples.items()}
            report["cases"].append(dict(tool=tool, input=filename, bytes=path.stat().st_size,
                                        input_sha256=digest(path), args=prefix+["INPUT"]+suffix+["-O","OUTPUT"],
                                        stdout_sha256=expected[0], output_sha256=expected[1],
                                        wall_ns=samples, median_seconds=times, speedup=times["gatk"]/times["rust"]))
            print(tool, filename, times, flush=True)
            args.out.write_text(json.dumps(report, indent=2) + "\n")

if __name__ == "__main__":
    main()
