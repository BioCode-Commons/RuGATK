"""Extract the argument parser and logging dependencies from the pinned distribution."""
import argparse
from collections import Counter
from pathlib import Path

from release_jar import LOCKS, build_locked_archive, write_entry


def write_contents(original, archive):
    names = (LOCKS / "header-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)):
        raise ValueError("Invalid header dependency names")
    counts = Counter(original.namelist())
    excluded = ("org/broadinstitute/hellbender/", "org/biocodecommons/",
                "htsjdk/samtools/SAMRecordSparkCodec")
    for name in names:
        if name.startswith("picard/") and name != "picard/cmdline/CommandLineProgram.class":
            raise ValueError(f"Unexpected Picard command class {name}")
        if counts[name] != 1 or (name.startswith(excluded) and name != "org/broadinstitute/hellbender/"):
            raise ValueError(f"Unexpected release dependency {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "header-release.sha256", write_contents)
