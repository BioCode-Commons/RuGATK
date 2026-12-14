"""Extract original release entries needed by the SplitCRAM parser and stream providers."""
import argparse
from collections import Counter
from pathlib import Path
from release_jar import LOCKS, build_locked_archive, write_entry

# GATK 4.7.0.0 build.gradle relocates the external Guava library into this namespace.
RELOCATED_GUAVA = "org/broadinstitute/hellbender/relocated/com/google/common/"


def write_contents(original, archive):
    names = (LOCKS / "cram-stream-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)):
        raise ValueError("Invalid cloud dependency names")
    counts = Counter(original.namelist())
    for name in names:
        application_member = name.startswith(("org/broadinstitute/hellbender/", "org/biocodecommons/", "picard/"))
        if counts[name] != 1 or (application_member and not name.startswith(RELOCATED_GUAVA)):
            raise ValueError(f"Unexpected release dependency {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "cram-stream-release.sha256", write_contents)
