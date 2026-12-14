"""Package SplitIntervals' original Picard scatterers and CLI help from GATK 4.7.0.0."""
import argparse
from pathlib import Path

from extract_variant_usage import write_usage
from release_jar import build_locked_archive, write_entry


def write_contents(release, original, archive):
    for name in sorted(original.namelist()):
        if name.startswith("picard/util/IntervalList/") and name.endswith(".class"):
            write_entry(archive, name, original.read(name))
    write_usage(release, archive, tools=("SplitIntervals",))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    release = args.release.resolve()
    build_locked_archive(release, args.destination, "picard-scatter.sha256",
                         lambda original, archive: write_contents(release, original, archive))
