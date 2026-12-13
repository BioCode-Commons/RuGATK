"""Build the genotype worker's classpath from the pinned GATK release."""

import argparse
import hashlib
import os
from pathlib import Path
import tempfile
from zipfile import ZipFile, ZipInfo


RELEASE_SHA256 = "882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365"
ROOT = Path(__file__).resolve().parents[1]
LOCK = ROOT / "src/main/rust/bridge/commons-math3-3.5.sha256"
NOTICES = ROOT / "licenses/commons-math3-3.5"
PREFIXES = (
    "org/apache/commons/math3/",
    "assets/org/apache/commons/math3/",
    "META-INF/maven/org.apache.commons/commons-math3/",
)


def digest(stream):
    result = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        result.update(block)
    return result.hexdigest()


def write_entry(jar, name, data):
    # Fixed timestamps, permissions and uncompressed entries make the JAR reproducible.
    entry = ZipInfo(name)
    entry.create_system = 3
    entry.external_attr = 0o100644 << 16
    jar.writestr(entry, data)


def extract(release, destination):
    expected, filename = LOCK.read_text(encoding="ascii").split()
    destination.mkdir(parents=True, exist_ok=True)
    with release.open("rb") as source:
        if digest(source) != RELEASE_SHA256:
            raise ValueError("Expected the official GATK 4.7.0.0 local JAR")
        source.seek(0)
        with ZipFile(source) as original, tempfile.TemporaryDirectory(dir=destination) as temp:
            output = Path(temp) / filename
            entries = sorted(
                n for n in original.namelist() if n.startswith(PREFIXES) and not n.endswith("/")
            )
            with ZipFile(output, "w") as result:
                for name in entries:
                    write_entry(result, name, original.read(name))
                for name in ("LICENSE.txt", "NOTICE.txt"):
                    write_entry(result, "META-INF/" + name, (NOTICES / name).read_bytes())
            with output.open("rb") as stream:
                if digest(stream) != expected:
                    raise ValueError("Extracted Commons Math classpath has an unexpected SHA-256")
            os.replace(output, destination / filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    extract(args.release, args.destination)
