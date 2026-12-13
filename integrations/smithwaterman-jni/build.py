#!/usr/bin/env python3
"""Build the opt-in Rust SW JNI library and classpath shim against GATK 4.7.0.0."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from upstream import pinned_jar


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gatk-jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    project = Path(__file__).resolve().parent
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    jar = pinned_jar(args.gatk_jar)
    cargo_output = Path(os.environ.get("CARGO_TARGET_DIR", output / "cargo-target")).resolve()
    subprocess.run(["cargo", "build", "--locked", "--release", "--manifest-path",
                    project / "Cargo.toml", "--target-dir", cargo_output], check=True)
    variant = {"darwin": "libgatk_sw_jni.dylib", "linux": "libgatk_sw_jni.so", "win32": "gatk_sw_jni.dll"}
    library = variant.get(sys.platform)
    if library is None:
        parser.error(f"unsupported JVM shared library platform {sys.platform}")
    shutil.copy2(cargo_output / "release" / library, output / library)
    classes = output / "classes"
    classes.mkdir(exist_ok=True)
    source = project / "src/main/java/org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner.java"
    subprocess.run(["javac", "--release", "17", "-classpath", jar, "-d", classes, source], check=True)
    subprocess.run(["jar", "--create", "--file", output / "gatk-rust-sw.jar",
                    "-C", classes, "org/broadinstitute/hellbender/utils/smithwaterman"], check=True)


if __name__ == "__main__":
    main()
