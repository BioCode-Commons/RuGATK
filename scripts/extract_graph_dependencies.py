"""Keep JGraphT bytecode from the pinned GATK distribution for local assembly."""
import argparse
from pathlib import Path

from release_jar import build_locked_archive, write_entry


def write_contents(original, archive):
    for name in sorted(original.namelist()):
        if name.startswith("org/jgrapht/") and name.endswith(".class"):
            write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "jgrapht.sha256", write_contents)
