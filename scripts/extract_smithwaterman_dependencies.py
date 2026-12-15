"""Extract the original GKL and native-binding entries used by the Smith-Waterman factory."""
import argparse
from collections import Counter
from pathlib import Path

from release_jar import LOCKS, build_locked_archive, write_entry


def write_contents(original, archive):
    names = (LOCKS / "smithwaterman-release.entries").read_text(encoding="ascii").splitlines()
    if names != sorted(set(names)):
        raise ValueError("Invalid Smith-Waterman dependency entry list")
    entries = Counter(original.namelist())
    for name in names:
        if entries[name] != 1:
            raise ValueError(f"Missing or repeated Smith-Waterman dependency {name}")
        write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "smithwaterman-release.sha256", write_contents)
