#!/usr/bin/env python3
"""Compare full VCF and gVCF bytes from GATK HaplotypeCaller on measured reads."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

from upstream import pinned_jar, sha256


def run_pair(args, mode, library):
    common = ["HaplotypeCaller", "-R", args.reference.resolve(), "-I", args.reads.resolve(),
              "-L", args.interval, "--smith-waterman", "JAVA", "--native-pair-hmm-threads", "1",
              "--add-output-vcf-command-line", "false", "--create-output-variant-index", "false"]
    if mode == "gvcf":
        common += ["-ERC", "GVCF"]
    primary_output = "calls.g.vcf" if mode == "gvcf" else "calls.vcf"
    java = os.environ.get("JAVA", "java")
    jar = args.gatk_jar.resolve()
    plugin = args.plugin_dir.resolve()
    products = {}
    for backend in ("upstream", "hybrid"):
        directory = args.output.resolve() / mode / backend
        directory.mkdir(parents=True, exist_ok=True)
        command = [java, "-Xmx2g"]
        if backend == "hybrid":
            command += ["-Dgatk.rs.sw.counts=true", f"-Dgatk.rs.sw.library={library}",
                        "-cp", os.pathsep.join(map(str, (plugin / "gatk-rust-sw.jar", jar)))]
        else:
            command += ["-cp", str(jar)]
        command += ["org.broadinstitute.hellbender.Main", *common, "-O", primary_output]
        log = directory / "caller.log"
        with log.open("wb") as stream:
            run = subprocess.run(command, cwd=directory, stdout=stream, stderr=subprocess.STDOUT)
        if run.returncode:
            raise SystemExit(f"{backend} {mode} exited {run.returncode}; see {log}")
        products[backend] = directory / primary_output
        if backend == "hybrid":
            matches = re.findall(r"^GATK_RS_SW_COUNTS softclip=(\d+) ignore=(\d+) indel=(\d+) leading_indel=(\d+)$",
                                 log.read_text(), re.M)
            if not matches or sum(map(int, matches[-1])) == 0:
                raise SystemExit(f"Rust SW was not invoked for {mode}; see {log}")
            counts = list(map(int, matches[-1]))
    if not products["upstream"].is_file() or not products["hybrid"].is_file():
        raise SystemExit(f"missing {mode} output")
    left, right = sha256(products["upstream"]), sha256(products["hybrid"])
    if left != right:
        raise SystemExit(f"{mode} differed: upstream {left}, hybrid {right}; see {args.output / mode}")
    with products["hybrid"].open("rb") as data:
        rows = sum(not line.startswith(b"#") for line in data)
    if rows == 0:
        raise SystemExit(f"empty {mode} call set")
    print(f"{mode}: records={rows} bytes={products['hybrid'].stat().st_size} sha256={right} "
          f"rust_sw_calls={sum(counts)} softclip={counts[0]} ignore={counts[1]} "
          f"indel={counts[2]} leading_indel={counts[3]}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gatk-jar", type=Path, required=True)
    parser.add_argument("--plugin-dir", type=Path, required=True)
    parser.add_argument("--reads", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--interval", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.gatk_jar = pinned_jar(args.gatk_jar)
    # Reserve a fresh directory for each comparison. No prior VCF or gVCF
    # can satisfy a missing-output check in this invocation.
    args.output.mkdir(parents=True, exist_ok=True)
    args.output = Path(tempfile.mkdtemp(prefix="sw-verify-", dir=args.output.resolve()))
    print(f"Verification artifacts: {args.output}", flush=True)
    libraries = [p for p in args.plugin_dir.resolve().iterdir()
                 if p.name in ("libgatk_sw_jni.so", "libgatk_sw_jni.dylib", "gatk_sw_jni.dll")]
    if len(libraries) != 1:
        parser.error("--plugin-dir must contain exactly one built Rust SW shared library")
    for mode in ("vcf", "gvcf"):
        run_pair(args, mode, libraries[0])


if __name__ == "__main__":
    main()
