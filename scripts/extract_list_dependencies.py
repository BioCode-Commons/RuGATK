"""Extract the Commons Collections 3 ListUtils used by AlleleLikelihoods."""
import argparse
from pathlib import Path

from release_jar import build_locked_archive, write_entry


def write_contents(original, archive):
    name = "org/apache/commons/collections/ListUtils.class"
    if original.namelist().count(name) != 1:
        raise ValueError("Missing or repeated Commons Collections 3 ListUtils")
    write_entry(archive, name, original.read(name))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "commons-collections-list.sha256", write_contents)
