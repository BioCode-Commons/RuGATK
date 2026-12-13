"""Build the HTSJDK classpath for the FASTA writer from the pinned GATK release."""

import argparse
from collections import Counter
from pathlib import Path

from release_jar import LOCKS, build_locked_archive, write_entry


def write_contents(original, archive):
    names = (LOCKS / "reference-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)):
        raise ValueError("Invalid reference dependency entry list")
    entries = Counter(original.namelist())
    for name in names:
        if entries[name] != 1 or name.startswith(("org/broadinstitute/", "htsjdk/samtools/SAMRecordSparkCodec")):
            raise ValueError(f"Unexpected GATK release entry {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "reference-release.sha256", write_contents)
