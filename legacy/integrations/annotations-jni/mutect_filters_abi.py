"""Install the Mutect filtering kernels in their original release JAR positions."""
from copy import copy
import os
from pathlib import Path
from shutil import copyfileobj
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import hard_filters_abi
import allele_quality_abi
import depth_fraction_abi
import contamination_filter_abi
import filtering_output_stats_abi
import threshold_abi
from native_overlay import Pool, Reader, rewrite, u2
from read_orientation_abi import member_table, native_method

PACKAGE = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/"


def local_bindings(data, owner, targets):
    # Adding a separate classpath entry changes the identity-hash order of the
    # ErrorType keys consumed by ErrorProbabilities before its three-factor product.
    mapped, bindings = rewrite(data, owner, targets, owner)
    reader = Reader(mapped)
    version = reader.take(8)
    pool = Pool(reader)
    start = reader.pos
    reader.take(6)
    reader.take(2 * reader.u2())
    header = mapped[start:reader.pos]
    fields, field_data = member_table(reader)
    methods, method_data = member_table(reader)
    declarations = b"".join(native_method(pool, binding, 0x110a) for binding in bindings)
    return (version + pool.emit() + header + u2(fields) + field_data
            + u2(methods + len(bindings)) + method_data + declarations + mapped[reader.pos:])


def install(stock, destination, annotations):
    threshold = PACKAGE + "ThresholdCalculator"
    list_argument = "(Ljava/util/List;D)D"
    contamination = PACKAGE + "ContaminationFilter"
    targets = {
        contamination: {
            ("lambda$calculateErrorProbabilityForAlleles$7", "([D[DI[ID[D[D[D[DI)V"):
                contamination_filter_abi.likelihoods,
        },
        PACKAGE + "FilteringOutputStats": filtering_output_stats_abi.targets(),
        threshold: {
            ("relearnThresholdAndClearAcumulatedProbabilities", "()V"): threshold_abi.learn,
            ("calculateThresholdBasedOnOptimalFScore", list_argument): threshold_abi.optimal,
            ("calculateThresholdBasedOnFalseDiscoveryRate", list_argument): threshold_abi.fdr,
            ("lambda$calculateThresholdBasedOnOptimalFScore$0", "(Ljava/lang/Double;)D"): threshold_abi.complement,
        },
    }
    targets.update(hard_filters_abi.targets(PACKAGE))
    targets.update(allele_quality_abi.targets(PACKAGE))
    targets.update(depth_fraction_abi.targets(PACKAGE))
    replacements = {owner + ".class": local_bindings(stock.read(owner + ".class"), owner, methods)
                    for owner, methods in targets.items()}
    # Install transport methods on the original class. Searching the classpath
    # must encounter precisely the same entries in the same order as the release.
    with TemporaryDirectory(dir=destination.parent) as tmp:
        work = Path(tmp)
        source = Path(__file__).resolve().parent / "threshold"
        java_home = os.environ.get("JAVA_HOME")
        bin_dir = Path(java_home) / "bin" if java_home else Path()
        subprocess.run([bin_dir / "javac", "--release", "17", "-g", "-cp", stock.filename, "-d", work,
                        source / "ThresholdBindings.java", source / "InstallThresholdAccess.java"], check=True)
        target = work / "original.class"
        target.write_bytes(replacements[threshold + ".class"])
        subprocess.run([bin_dir / "java", "-cp", os.pathsep.join([str(work), str(stock.filename)]),
                        "InstallThresholdAccess", target, work / "ThresholdBindings.class"], check=True)
        replacements[threshold + ".class"] = target.read_bytes()
    # Carry every already-installed annotation into this tool's original release JAR.
    for info in annotations.infolist():
        if info.filename.endswith(".class"):
            # This tool calls the native likelihood loop on its declaring class.
            # Other tools use the same Rust function through the annotations bridge.
            if info.filename == contamination + ".class":
                continue
            if info.filename in replacements:
                raise ValueError(f"Overlapping Mutect and annotation bindings for {info.filename}")
            replacements[info.filename] = annotations.read(info)
    with ZipFile(destination, "w") as jar:
        for info in stock.infolist():
            if info.filename in replacements:
                jar.writestr(copy(info), replacements.pop(info.filename))
            else:
                with stock.open(info) as source, jar.open(copy(info), "w") as output:
                    copyfileobj(source, output, length=1024 * 1024)
        for name, data in replacements.items():
            jar.writestr(copy(annotations.getinfo(name)), data)
        jar.comment = stock.comment
