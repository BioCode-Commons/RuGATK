"""Build the genotype worker's classpath from the pinned GATK release."""

import argparse
from pathlib import Path

from release_jar import ROOT, build_locked_archive, write_entry


NOTICES = ROOT / "licenses/commons-math3-3.5"
PREFIXES = (
    "org/apache/commons/math3/",
    "assets/org/apache/commons/math3/",
    "META-INF/maven/org.apache.commons/commons-math3/",
)


def write_contents(original, archive):
    entries = sorted(n for n in original.namelist() if n.startswith(PREFIXES) and not n.endswith("/"))
    for name in entries:
        write_entry(archive, name, original.read(name))
    for name in ("LICENSE.txt", "NOTICE.txt"):
        write_entry(archive, "META-INF/" + name, (NOTICES / name).read_bytes())


def extract(release, destination):
    build_locked_archive(release, destination, "commons-math3-3.5.sha256", write_contents)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    extract(args.release, args.destination)
