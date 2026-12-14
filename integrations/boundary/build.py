#!/usr/bin/env python3
"""Build the RuGATK boot jar and its JVM flags against the pinned GATK 4.7.0.0 local jar.

Writes three files to --out (default: target/boundary at the repository root):
  rugatk-boot.jar  every .java file under integrations/boundary/java, compiled with
                   `javac --release 17 -cp <pinned jar>`; only classes under
                   org/biocodecommons/rugatk/ and a minimal manifest, byte-reproducible
  add-opens.args   a java @argfile with the pinned manifest's Add-Opens as --add-opens flags
  gatk-tools.txt   the commands of the pinned jar as stock Main finds them
                   (`gatk|picard <TAB> name <TAB> class`), which the launcher reads to route
                   GATK commands natively and Picard and unknown commands to stock

Adding a Java source file needs no edit here. javac comes from JAVA_HOME, else from PATH.

Usage: build.py --gatk-jar "$GATK_LOCAL_JAR" [--out DIR]
"""

import argparse
import hashlib
import os
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

import add_opens

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = HERE.parent.parent / "target" / "boundary"
SOURCES = HERE / "java"
PACKAGE = "org/biocodecommons/rugatk/"
PINNED_SHA256 = "882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365"
BOOT_JAR = "rugatk-boot.jar"
ARGS = "add-opens.args"
TOOLS = "gatk-tools.txt"
MANIFEST = b"Manifest-Version: 1.0\r\nCreated-By: RuGATK integrations/boundary/build.py\r\n\r\n"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as data:
        for block in iter(lambda: data.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def jdk_tool(name):
    home = os.environ.get("JAVA_HOME")
    return str(Path(home) / "bin" / name) if home else shutil.which(name) or name


def write_entry(archive, name, data):
    # A fixed time and mode with stored entries make the jar byte-reproducible.
    entry = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
    entry.create_system = 3
    entry.external_attr = 0o100644 << 16
    archive.writestr(entry, data, compress_type=zipfile.ZIP_STORED)


def build(jar, out):
    actual = sha256(jar)
    if actual != PINNED_SHA256:
        raise SystemExit(f"{jar}: SHA-256 {actual}; expected the GATK 4.7.0.0 local jar {PINNED_SHA256}")
    sources = sorted(SOURCES.rglob("*.java"))
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as temporary:
        stage = Path(temporary)
        classes = stage / "classes"
        classes.mkdir()
        # -proc:none: the pinned jar carries annotation processors (log4j, AutoValue) that
        # javac would otherwise run and whose output could end up in the boot jar.
        subprocess.run(
            [jdk_tool("javac"), "--release", "17", "-proc:none", "-encoding", "UTF-8",
             "-Xlint:all", "-Werror", "-cp", str(jar), "-d", str(classes), *map(str, sources)],
            check=True,
        )
        entries = sorted(p.relative_to(classes).as_posix() for p in classes.rglob("*") if p.is_file())
        stray = [e for e in entries if not (e.startswith(PACKAGE) and e.endswith(".class"))]
        if stray:
            raise SystemExit(f"the boot jar may hold only classes under {PACKAGE}: {stray}")
        with zipfile.ZipFile(stage / BOOT_JAR, "w") as archive:
            write_entry(archive, "META-INF/MANIFEST.MF", MANIFEST)
            for name in entries:
                write_entry(archive, name, (classes / name).read_bytes())

        flags = add_opens.flags(jar)
        (stage / ARGS).write_text("".join(flag + "\n" for flag in flags), encoding="ascii")
        # `java -jar` skips entries the JDK lacks; the flags would print a WARNING instead.
        # This checks the default module graph only. Options that restrict it at run time
        # (--limit-modules and the like) are unsupported in native mode; see docs/BOUNDARY.md.
        check = subprocess.run([jdk_tool("java"), "@" + str(stage / ARGS), "-version"],
                               capture_output=True, text=True, check=True)
        warnings = [line for line in check.stderr.splitlines() if line.startswith("WARNING")]
        if warnings:
            raise SystemExit("this JDK lacks modules or packages named by Add-Opens:\n" + "\n".join(warnings))

        listing = subprocess.run(
            [jdk_tool("java"), "@" + str(stage / ARGS), "-cp", f"{jar}{os.pathsep}{stage / BOOT_JAR}",
             "org.biocodecommons.rugatk.boot.ListTools"],
            capture_output=True, text=True, check=True)
        tools = listing.stdout
        (stage / TOOLS).write_text(tools, encoding="ascii")

        for name in (BOOT_JAR, ARGS, TOOLS):
            (stage / name).replace(out / name)
    print(f"{out / BOOT_JAR}: {len(entries)} classes")
    print(f"{out / ARGS}: {len(flags)} flags")
    print(f"{out / TOOLS}: {len(tools.splitlines())} commands")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gatk-jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help=f"output directory (default: {DEFAULT_OUT})")
    args = parser.parse_args()
    build(args.gatk_jar.resolve(), args.out.resolve())


if __name__ == "__main__":
    main()
