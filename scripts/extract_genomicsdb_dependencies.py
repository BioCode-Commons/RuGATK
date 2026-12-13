"""Extract the original GenomicsDB query classes, protobuf dependencies and native libraries."""
import argparse
from collections import Counter
from pathlib import Path

from release_jar import LOCKS, build_locked_archive, write_entry


def write_contents(original, archive):
    names = (LOCKS / "genomicsdb-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)):
        raise ValueError("Invalid GenomicsDB dependency entry list")
    entries = Counter(original.namelist())
    for name in names:
        if entries[name] != 1:
            raise ValueError(f"Missing or repeated GenomicsDB dependency {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "genomicsdb-release.sha256", write_contents)
