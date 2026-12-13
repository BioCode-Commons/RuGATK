#!/usr/bin/env python3
"""Compare Rust scalar kernels to a GATK jar on observed genomic alignments.

Use GATK 4.7.0.0's local jar, Java 17, Cargo, an aligned SAM/BAM, and an
uncompressed matching FASTA. A FASTA slice named contig:start-end is also
accepted. Only primary, mapped, unspliced reads with full SEQ/QUAL and a
complete reference window are selected, in their original file order. SAM
stores reverse-strand bases/qualities in the orientation needed here.
"""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reads", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--gatk-jar", required=True, type=Path)
    parser.add_argument("--pairhmm-math", choices=["native", "jdk", "both"], default="jdk",
                        help="select native math, java.lang.Math via JNI, or test each backend")
    parser.add_argument("--release", action="store_true", help="test optimized Rust code")
    parser.add_argument("--limit", default=64, type=int)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    project = Path(__file__).resolve().parents[1]
    sources = project / "src/test/java/org/broadinstitute/hellbender/utils"
    with tempfile.TemporaryDirectory(prefix="gatk-rs-read-kernels-") as tmp:
        scratch = Path(tmp)
        jar = args.gatk_jar.resolve()
        with zipfile.ZipFile(jar) as archive:
            manifest = archive.read("META-INF/MANIFEST.MF").splitlines()
        if b"Implementation-Version: 4.7.0.0" not in manifest:
            parser.error("--gatk-jar must contain GATK 4.7.0.0")
        subprocess.run(["javac", "-cp", jar, "-d", tmp, sources / "pairhmm/PairHMMOracle.java",
                        sources / "smithwaterman/SmithWatermanOracle.java"], check=True)
        subprocess.run(["java", "-cp", os.pathsep.join((tmp, str(jar))),
                        "org.broadinstitute.hellbender.utils.pairhmm.PairHMMOracle",
                        args.reads.resolve(), args.reference.resolve(), scratch, str(args.limit)],
                       check=True)
        env = dict(os.environ, GATK_RS_READ_ORACLES=tmp)
        # Both Rust tests read the same temporary files containing the observed
        # inputs and the independent JAR results. A missing comparison is fatal.
        failed = []
        checks = [("smithwaterman", "smithwaterman")]
        if args.pairhmm_math in ("native", "both"):
            checks.append(("pairhmm", "pairhmm"))
        if args.pairhmm_math in ("jdk", "both"):
            checks.append(("jdk_math", "pairhmm"))
        for name, oracle in checks:
            tsv = scratch / (oracle + ".tsv")
            print(f"{name} Java oracle SHA-256 {sha256(tsv)}", flush=True)
            profile = ["--release"] if args.release else []
            features = ["--features", "jdk-math"] if name == "jdk_math" else []
            proc = subprocess.run(["cargo", "test", "--locked", *profile, *features, "--lib", "real_read_" + name,
                                   "--", "--ignored", "--nocapture"], env=env, cwd=project,
                                  stdout=subprocess.PIPE, text=True)
            print(proc.stdout, end="")
            if proc.returncode or "1 passed" not in proc.stdout:
                failed.append(name)
        if failed:
            raise SystemExit(f"Real-read comparisons failed for: {', '.join(failed)}")


if __name__ == "__main__":
    main()
