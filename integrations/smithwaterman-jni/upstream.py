"""Artifact identity shared by the build and end-to-end comparison."""

import hashlib
from pathlib import Path

GATK_4_7_LOCAL_SHA256 = "882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365"


def sha256(path):
    hasher = hashlib.sha256()
    with Path(path).open("rb") as data:
        for block in iter(lambda: data.read(1 << 20), b""):
            hasher.update(block)
    return hasher.hexdigest()


def pinned_jar(path):
    jar = Path(path).resolve()
    actual = sha256(jar)
    if actual != GATK_4_7_LOCAL_SHA256:
        raise SystemExit(f"Unexpected GATK jar SHA-256 {actual}; expected {GATK_4_7_LOCAL_SHA256}")
    return jar
