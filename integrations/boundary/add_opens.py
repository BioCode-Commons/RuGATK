#!/usr/bin/env python3
"""Translate a jar manifest's Add-Exports and Add-Opens into java command-line flags.

`java -jar` applies these main-section attributes of the main jar by exporting or opening
each listed `<module>/<package>` to all unnamed modules. `java -cp` ignores them, so a
launcher that puts the pinned jar on the class path passes the equivalent flags instead:
`--add-exports=<module>/<package>=ALL-UNNAMED` and `--add-opens=<module>/<package>=ALL-UNNAMED`,
exports first and each in manifest order, as the JDK launcher applies them.

Differences from -jar that this cannot paper over, and that build.py checks instead:
- `-jar` silently skips an entry whose module or package is missing from the running JDK;
  the flag makes java print a WARNING on stderr.
- Launcher-Agent-Class and Enable-Native-Access have no flag here; their presence is an error.

Multi-Release needs no flag: the class path honours it too.

Usage: add_opens.py JAR [--out FILE]
Prints the flags one per line, which is also the format of a java @argfile.
"""

import argparse
import sys
import zipfile
from pathlib import Path

# Attribute (lower case) -> flag, in the order the JDK launcher applies them.
TRANSLATED = (("add-exports", "--add-exports"), ("add-opens", "--add-opens"))
UNSUPPORTED = ("launcher-agent-class", "enable-native-access")


def main_attributes(manifest):
    """Returns the manifest's main-section attributes with lower-case names (JAR file spec)."""
    attributes = {}
    name = None
    for line in manifest.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n").split("\n"):
        if line == "":
            break  # The main section ends at the first blank line.
        if line.startswith(" "):
            if name is None:
                raise ValueError("manifest starts with a continuation line")
            attributes[name] += line[1:]
            continue
        key, separator, value = line.partition(": ")
        if not separator:
            raise ValueError(f"malformed manifest line {line!r}")
        name = key.lower()
        if name in attributes:
            raise ValueError(f"duplicate manifest attribute {key}")
        attributes[name] = value
    return attributes


def flags(jar):
    """Returns the java flags equivalent to the jar's Add-Exports and Add-Opens attributes."""
    with zipfile.ZipFile(jar) as archive:
        attributes = main_attributes(archive.read("META-INF/MANIFEST.MF"))
    present = [name for name in UNSUPPORTED if name in attributes]
    if present:
        raise ValueError(f"{jar}: no flag equivalent for manifest attributes {present}")
    result = []
    for attribute, flag in TRANSLATED:
        # The JDK splits on single spaces and trims each entry.
        for entry in filter(None, (e.strip() for e in attributes.get(attribute, "").split(" "))):
            module, separator, package = entry.partition("/")
            if not (module and separator and package) or "/" in package:
                raise ValueError(f"{jar}: malformed {attribute} entry {entry!r}")
            result.append(f"{flag}={module}/{package}=ALL-UNNAMED")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("jar", type=Path)
    parser.add_argument("--out", type=Path, help="write a java @argfile instead of printing")
    args = parser.parse_args()
    text = "".join(flag + "\n" for flag in flags(args.jar))
    if args.out:
        args.out.write_text(text, encoding="ascii")
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
