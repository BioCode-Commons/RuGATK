"""Install the annotation implementations with the original GATK 4.7.0.0 runtime."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "jvm-abi"))
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
from functools import partial
import data_abi
import allele_data_abi
import raw_abi
from native_overlay import bridge, executable_manifest, rewrite
from release_jar import RELEASE_SHA256, digest, write_entry

PREFIX = "org/broadinstitute/hellbender/"
OWNER = PREFIX + "rust/Annotations"
ANNOTATE = (
    "(L" + PREFIX + "engine/ReferenceContext;Lhtsjdk/variant/variantcontext/VariantContext;"
    "L" + PREFIX + "utils/genotyper/AlleleLikelihoods;)Ljava/util/Map;"
)
METHODS = {
    "ChromosomeCounts": ("chromosomeCounts", "chromosomeCountKeys", 47, 57),
    "SampleList": ("sampleList", "sampleListKeys", 33, 56),
    "GenotypeSummaries": ("genotypeSummaries", "genotypeSummaryKeys", 38, 64),
}
LIBRARIES = {
    "linux": "libgatk_annotations_jni.so",
    "darwin": "libgatk_annotations_jni.dylib",
    "win32": "gatk_annotations_jni.dll",
}


def install(release, output):
    output.mkdir(parents=True, exist_ok=True)
    name = LIBRARIES[sys.platform]
    runtime = "gatk-package-4.7.0.0-local.jar"
    cargo = Path(os.environ.get("CARGO_TARGET_DIR", output / "cargo-target")).resolve()
    with tempfile.TemporaryDirectory(dir=output) as temporary:
        stage = Path(temporary)
        shutil.copyfile(release, stage / runtime)
        with (stage / runtime).open("rb") as original:
            if digest(original) != RELEASE_SHA256:
                raise ValueError("Expected the official GATK 4.7.0.0 local jar")
        subprocess.run(
            ["cargo", "build", "--release", "--locked", "--manifest-path", HERE / "Cargo.toml",
             "--target-dir", cargo],
            check=True,
        )
        executable = "allele-data-layout" + (".exe" if sys.platform == "win32" else "")
        constructor_actions = subprocess.check_output([cargo / "release" / executable], text=True).splitlines()
        with zipfile.ZipFile(stage / runtime) as stock, zipfile.ZipFile(
            stage / "gatk-rust-annotations.jar", "w"
        ) as overlay:
            manifest = executable_manifest(stock.read("META-INF/MANIFEST.MF"), runtime)
            write_entry(overlay, "META-INF/MANIFEST.MF", manifest)
            methods = []
            targets = {
                simple: {
                    ("annotate", ANNOTATE): (annotate, line),
                    ("getKeyNames", "()Ljava/util/List;"): (keys, key_line),
                }
                for simple, (annotate, keys, line, key_line) in METHODS.items()
            }
            targets["RawGtCount"] = {
                ("combineRawData", "(Ljava/util/List;Ljava/util/List;)Ljava/util/Map;"): ("rawGtCombine", 50)
            }
            data_class = "allelespecific/ReducibleAnnotationData"
            allele = "Lhtsjdk/variant/variantcontext/Allele;"
            obj = "Ljava/lang/Object;"
            targets[data_class] = {
                ("<init>", "(Ljava/lang/String;)V"): ("dataInitialize", 21),
                ("getRawData", "()Ljava/lang/String;"): ("dataRaw", 29),
                ("getAlleles", "()Ljava/util/List;"): partial(data_abi.map_access, "dataAlleles"),
                ("hasAttribute", "(" + allele + ")Z"): partial(data_abi.map_access, "dataHas"),
                ("getAttribute", "(" + allele + ")" + obj): partial(data_abi.map_access, "dataGet"),
                ("putAttribute", "(" + allele + obj + ")V"): partial(data_abi.map_access, "dataPut"),
                ("setAttributeMap", "(Ljava/util/Map;)V"): ("dataSetMap", 73),
                ("getAttributeMap", "()Ljava/util/Map;"): ("dataMap", 79),
                ("validateAllelesList", "()V"): data_abi.validation,
            }
            for simple, mapped in targets.items():
                owner = PREFIX + "tools/walkers/annotator/" + simple
                path = owner + ".class"
                # Object.<init> and the final rawData write must run in the actual Java constructor.
                prefix = bytes.fromhex("2a b7 0010 2a 2b b5 0012") if simple == data_class else b""
                data, added = rewrite(stock.read(path), owner, mapped, OWNER, prefix)
                write_entry(overlay, path, data)
                methods.extend(added)
            owner = PREFIX + "tools/walkers/annotator/MappingQualityRankSumTest"
            path = owner + ".class"
            element = "(L" + PREFIX + "utils/read/GATKRead;Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/OptionalDouble;"
            mapped = {
                ("getElementForRead", element): ("mappingQualityRankSumElement", 41),
                ("getKeyNames", "()Ljava/util/List;"): ("mappingQualityRankSumKeys", 37),
            }
            # The original invokestatic Utils.nonNull initializes Utils before reading the MQ.
            # Keep that class-initialization trigger, while the Rust method owns the null check.
            active_fields = {
                ("getElementForRead", element): (
                    PREFIX + "utils/Utils", "COMPARE_STRINGS_NULLS_FIRST", "Ljava/util/Comparator;"
                )
            }
            data, added = rewrite(stock.read(path), owner, mapped, OWNER, active_fields=active_fields)
            write_entry(overlay, path, data)
            methods.extend(added)
            allele_class = allele_data_abi.OWNER + ".class"
            data, added = allele_data_abi.rewrite_class(stock.read(allele_class), OWNER, constructor_actions)
            write_entry(overlay, allele_class, data)
            methods.extend(added)
            write_entry(overlay, raw_abi.OWNER + ".class", raw_abi.accessors())
            write_entry(overlay, OWNER + ".class", bridge(methods, OWNER, "rugatk.annotations.library"))
        shutil.copy2(cargo / "release" / name, stage / name)
        for filename in (runtime, name, "gatk-rust-annotations.jar"):
            (stage / filename).replace(output / filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gatk-jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    install(args.gatk_jar.resolve(), args.out.resolve())
