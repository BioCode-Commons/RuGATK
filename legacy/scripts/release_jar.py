"""Extract reproducible classpaths from the pinned GATK distribution."""

import hashlib
from pathlib import Path
import tempfile
from zipfile import ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
LOCKS = ROOT / "src/main/rust/bridge"
RELEASE_SHA256 = "882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365"


def digest(stream):
    result = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        result.update(block)
    return result.hexdigest()


def write_entry(jar, name, data):
    # Fixed timestamps, permissions and uncompressed entries make the JAR reproducible.
    entry = ZipInfo(name)
    entry.create_system = 3
    entry.external_attr = 0o100644 << 16
    jar.writestr(entry, data)


def build_locked_archive(release, destination, lock, write_contents):
    expected, filename = (LOCKS / lock).read_text(encoding="ascii").split()
    target = destination / filename
    if release.resolve() == target.resolve():
        raise ValueError("The dependency JAR requires a separate output path")
    with release.open("rb") as source:
        if digest(source) != RELEASE_SHA256:
            raise ValueError("Expected the official GATK 4.7.0.0 local JAR")
        source.seek(0)
        destination.mkdir(parents=True, exist_ok=True)
        with ZipFile(source) as original, tempfile.TemporaryDirectory(dir=destination) as temp:
            staged = Path(temp) / filename
            with ZipFile(staged, "w") as archive:
                write_contents(original, archive)
            with staged.open("rb") as stream:
                if digest(stream) != expected:
                    raise ValueError(f"Extracted {filename} has an unexpected SHA-256")
            staged.replace(target)
