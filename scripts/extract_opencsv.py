"""Extract the OpenCSV reader and writer classes from the pinned GATK release."""
import argparse
from pathlib import Path

from release_jar import build_locked_archive, write_entry


def write_contents(original, archive):
    for name in ("CSVWriter", "ResultSetHelper", "ResultSetHelperService"):
        entry = f"com/opencsv/{name}.class"
        if original.namelist().count(entry) != 1:
            raise ValueError(f"Missing or repeated OpenCSV class {name}")
        write_entry(archive, entry, original.read(entry))


def write_reader_contents(original, archive):
    classes = ("CSVIterator", "CSVParser$1", "CSVParser", "CSVParserBuilder",
               "CSVReader", "CSVReaderBuilder", "enums/CSVReaderNullFieldIndicator",
               "stream/reader/LineReader")
    for name in classes:
        entry = f"com/opencsv/{name}.class"
        if original.namelist().count(entry) != 1:
            raise ValueError(f"Missing or repeated OpenCSV class {name}")
        write_entry(archive, entry, original.read(entry))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build_locked_archive(args.release, args.destination, "opencsv-release.sha256", write_contents)
    build_locked_archive(args.release, args.destination, "opencsv-reader-release.sha256", write_reader_contents)
