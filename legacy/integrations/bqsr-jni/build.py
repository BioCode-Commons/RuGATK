"""Build the optional Rust BQSR callbacks against the locked release jar."""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from class_overlay import rewrite, bridge, BRIDGE
import array_abi

HERE=Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
from release_jar import digest, RELEASE_SHA256, write_entry
P="org/broadinstitute/hellbender/"
B=P+"tools/walkers/bqsr/BaseRecalibrator"
T=P+"transformers/BQSRReadTransformer"
D="L"+P+"utils/recalibration/RecalDatum;"
R="L"+P+"utils/read/GATKRead;"
F="L"+P+"engine/FeatureContext;"
C="L"+P+"engine/ReferenceContext;"

E=P+"utils/recalibration/BaseRecalibrationEngine"
S=P+"utils/recalibration/covariates/StandardCovariateList"
M="L"+P+"utils/recalibration/covariates/PerReadCovariateMatrix;"
TARGETS={
 E:{("updateRecalTablesForRead","(L"+P+"utils/recalibration/ReadRecalibrationInfo;)V"):("tryUpdate",None)},
 S:{("populatePerReadCovariateMatrix","("+R+"Lhtsjdk/samtools/SAMFileHeader;"+M+"Z)V"):("tryPopulate",None)},
 B:{
 ("requiresReference","()Z"):("requiresReference",133),
 ("getBQSRSpecificReadFilterList","()Ljava/util/List;"):("bqsrFilters",174),
 ("onTraversalStart","()V"):("baseStart",141),
 ("apply","("+R+C+F+")V"):("baseApply",187),
 ("onTraversalSuccess","()Ljava/lang/Object;"):("baseSuccess",192),
 },
 T:{
 ("getBoundedIntegerQual","(D)B"):("boundedQuality",239),
 ("hierarchicalBayesianQualityEstimate","(D"+D+D+"["+D+")D"):("hierarchicalQuality",263),
 },
}
def build(jar, out):
    out.mkdir(parents=True, exist_ok=True)
    library = "librugatk_bqsr_jni" + (".dylib" if sys.platform == "darwin" else ".so")
    runtime = "gatk-release.jar"
    overlay = "gatk-rust-bqsr.jar"
    cargo = Path(os.environ.get("CARGO_TARGET_DIR", out / "cargo")).resolve()
    with tempfile.TemporaryDirectory(dir=out) as temporary:
        stage = Path(temporary)
        shutil.copyfile(jar, stage / runtime)
        with (stage / runtime).open("rb") as source:
            checksum = digest(source)
        if checksum != RELEASE_SHA256:
            raise ValueError(f"Expected official GATK 4.7.0.0 local jar, found {checksum}")

        with zipfile.ZipFile(stage / runtime) as source, zipfile.ZipFile(stage / overlay, "w") as dest:
            manifest = source.read("META-INF/MANIFEST.MF")
            attributes, rest = manifest.split(b"\r\n\r\n", 1)
            if b"\r\nClass-Path:" in attributes:
                raise ValueError("Unexpected existing Class-Path in locked release")
            write_entry(dest, "META-INF/MANIFEST.MF", attributes + b"\r\nClass-Path: gatk-release.jar\r\n\r\n" + rest)
            declared = []
            for owner, methods in TARGETS.items():
                name = owner + ".class"
                blob, added = rewrite(source.read(name), owner, methods)
                write_entry(dest, name, blob)
                declared.extend(added)
            write_entry(dest, BRIDGE + ".class", bridge(declared))
            write_entry(dest, array_abi.OWNER + ".class", array_abi.build())

        subprocess.run(
            ["cargo", "build", "--release", "--locked", "--manifest-path", HERE / "Cargo.toml",
             "--target-dir", cargo],
            check=True,
        )
        shutil.copy2(cargo / "release" / library, stage / library)
        (stage / runtime).chmod(0o444)
        for name in (runtime, library, overlay):
            (stage / name).replace(out / name)


if __name__=="__main__":
 parser=argparse.ArgumentParser()
 parser.add_argument("--gatk-jar",type=Path,required=True)
 parser.add_argument("--out",type=Path,required=True)
 args=parser.parse_args();build(args.gatk_jar.resolve(),args.out.resolve())
