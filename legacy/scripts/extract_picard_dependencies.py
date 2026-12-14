"""Extract the Picard runtime entries provided by the pinned GATK distribution."""
import argparse
from collections import Counter
from pathlib import Path

from release_jar import LOCKS, build_locked_archive, write_entry


def write_picard(original, archive):
    names = (LOCKS / "picard-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)) or "META-INF/MANIFEST.MF" not in names:
        raise ValueError("Invalid Picard dependency entry list")
    occurrences = Counter(original.namelist())
    # Keep the release manifest first for JarInputStream users.
    for name in ["META-INF/MANIFEST.MF", *(n for n in names if n != "META-INF/MANIFEST.MF")]:
        if occurrences[name] != 1:
            raise ValueError(f"Missing or repeated Picard dependency entry {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "picard-archive.sha256", write_picard)
