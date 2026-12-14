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
import mutect_filters_abi
import contamination_filter_abi
import data_abi
import allele_data_abi
import heterozygosity_abi
import genotype_abi
import raw_abi
import read_orientation_abi
import pileup_summaries_abi
import pileup_counts_abi
import mq_zero_abi
import reference_bases_abi
import coverage_abi
import base_quality_abi
import strand_odds_abi
import fisher_abi
import depth_per_allele_abi
import select_variants_abi
import allele_fraction_abi
import inbreeding_abi
import mmq_abi
import qd_abi
import excess_abi
import dirichlet_abi
import frdbqd_abi
import table_abi
import left_align_abi
from native_overlay import bridge, code, executable_manifest, rewrite, u2
from release_jar import RELEASE_SHA256, digest, write_entry

PREFIX = "org/broadinstitute/hellbender/"
OWNER = "org/rugatk/bindings/Annotations"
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
        java_home = os.environ.get("JAVA_HOME")
        javac = str(Path(java_home) / "bin" / "javac") if java_home else "javac"
        subprocess.run([javac, "--release", "17", "-g", "-cp", str(stage / runtime),
                        "-d", str(stage), str(HERE / "readgroups/ReadGroupAccess.java")], check=True)
        mq_zero_key, mq_zero_format = subprocess.check_output(
            [cargo / "release" / executable, "--mapping-quality-zero"], text=True
        ).splitlines()
        mmq_key, mmq_include_ref, *mmq_read = subprocess.check_output(
            [cargo / "release" / executable, "--mapping-quality"], text=True
        ).splitlines()
        qd_key, *qd_predicates = subprocess.check_output(
            [cargo / "release" / executable, "--qual-by-depth"], text=True
        ).splitlines()
        qd_guards = tuple(map(qd_abi.guard, qd_predicates))
        ad_key, ad_initial, ad_ref, *ad_guards = subprocess.check_output(
            [cargo / "release" / executable, "--per-allele-depth"], text=True
        ).splitlines()
        eh_key, eh_format, eh_round, *eh_guards = subprocess.check_output(
            [cargo / "release" / executable, "--excess-het"], text=True
        ).splitlines()
        count_fields = subprocess.check_output([cargo / "release" / executable, "--genotype-counts"], text=True).splitlines()
        with zipfile.ZipFile(stage / runtime) as stock, zipfile.ZipFile(
            stage / "gatk-rust-annotations.jar", "w"
        ) as overlay:
            manifest = executable_manifest(stock.read("META-INF/MANIFEST.MF"), runtime)
            write_entry(overlay, "META-INF/MANIFEST.MF", manifest)
            methods = []
            owner = select_variants_abi.OWNER
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner,
                                  {select_variants_abi.METHOD: select_variants_abi.reorder}, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            targets = {
                simple: {
                    ("annotate", ANNOTATE): (annotate, line),
                    ("getKeyNames", "()Ljava/util/List;"): (keys, key_line),
                }
                for simple, (annotate, keys, line, key_line) in METHODS.items()
            }
            targets["ExcessHet"] = {
                ("annotate", ANNOTATE): excess_abi.typed_annotate(eh_guards, eh_format),
                ("calculateEH", "(" + excess_abi.VARIANT + excess_abi.GENOTYPES + ")" + excess_abi.PAIR): excess_abi.genotype_stream(int(eh_round)),
                ("getKeyNames", "()Ljava/util/List;"): excess_abi.typed_keys(eh_key),
                ("annotateRawData", ANNOTATE): ("excessRaw", 234),
                ("combineRawData", "(Ljava/util/List;Ljava/util/List;)Ljava/util/Map;"): ("excessCombine", 247),
                ("exactTest", "(III)D"): excess_abi.exact,
                ("calculateEH", "(L" + PREFIX + "utils/GenotypeCounts;I)Lorg/apache/commons/lang3/tuple/Pair;"): excess_abi.count_access,
            }
            targets["FisherStrand"] = {
                ("normalizeContingencyTable", "([[I)[[I"): fisher_abi.normalize,
                ("addExact", "([I)I"): fisher_abi.add_exact,
            }
            targets["StrandOddsRatio"] = {
                ("calculateSOR", "([[I)D"): strand_odds_abi.calculate_sor,
            }
            targets["RawGtCount"] = {
                ("combineRawData", "(Ljava/util/List;Ljava/util/List;)Ljava/util/Map;"): ("rawGtCombine", 50)
            }
            targets["ReferenceBases"] = {
                ("annotate", "(L" + PREFIX + "engine/ReferenceContext;Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/lang/String;"): reference_bases_abi.window,
                ("getNMiddleBases", "(Ljava/lang/String;I)Ljava/lang/String;"): reference_bases_abi.middle,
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
            targets["Coverage"] = {
                ("annotate", ANNOTATE): coverage_abi.annotate,
                ("getKeyNames", "()Ljava/util/List;"): coverage_abi.keys,
            }
            read = "L" + base_quality_abi.READ + ";"
            targets["BaseQualityRankSumTest"] = {
                ("getKeyNames", "()Ljava/util/List;"): base_quality_abi.keys,
                ("getReadBaseQuality", "(" + read + "Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/OptionalDouble;"):
                    base_quality_abi.value,
            }
            targets["MappingQualityZero"] = {
                ("getKeyNames", "()Ljava/util/List;"): mq_zero_abi.with_string(mq_zero_key, 6, 63),
                ("formattedValue", "(J)Ljava/lang/String;"): mq_zero_abi.with_string(mq_zero_format, 17, 59),
                ("lambda$annotate$1", "(" + read + ")Z"): mq_zero_abi.accepted_read,
                ("annotate", ANNOTATE): mq_zero_abi.annotate,
            }
            targets["MappingQuality"] = {
                ("aggregate", "(Ljava/util/List;)I"): mmq_abi.aggregate,
                ("includeRefAllele", "()Z"): mmq_abi.include_ref(int(mmq_include_ref)),
                ("getVcfKey", "()Ljava/lang/String;"): mq_zero_abi.with_string(mmq_key, 3, 35),
                ("getValueForRead", "(" + read + "Lhtsjdk/variant/variantcontext/VariantContext;)Ljava/util/OptionalInt;"):
                    mmq_abi.read_value(mmq_read),
            }
            targets["QualByDepth"] = {
                ("annotate", ANNOTATE): qd_abi.annotate(qd_guards),
                ("fixTooHighQD", "(D)D"): qd_abi.fix,
                ("getDepth", "(Lhtsjdk/variant/variantcontext/GenotypesContext;L" + PREFIX +
                 "utils/genotyper/AlleleLikelihoods;)I"): qd_abi.depth(qd_guards),
                ("getKeyNames", "()Ljava/util/List;"): mq_zero_abi.with_string(qd_key,6,149),
            }
            targets["InbreedingCoeff"] = {
                ("calculateIC", "(" + inbreeding_abi.VARIANT + inbreeding_abi.GENOTYPES
                 + ")Lorg/apache/commons/lang3/tuple/Pair;"): inbreeding_abi.cohort,
            }
            targets["allelespecific/AS_InbreedingCoeff"] = {
                ("calculateIC", "(" + inbreeding_abi.VARIANT + inbreeding_abi.ALLELE
                 + inbreeding_abi.CALCULATOR + ")D"): inbreeding_abi.allele_specific,
            }
            targets["DepthPerAlleleBySample"] = depth_per_allele_abi.methods(
                ad_key, int(ad_initial), int(ad_ref), ad_guards
            )
            targets["AlleleFraction"] = {
                ("annotate", allele_fraction_abi.DESCRIPTOR): allele_fraction_abi.annotate,
            }
            for simple, mapped in targets.items():
                owner = PREFIX + "tools/walkers/annotator/" + simple
                path = owner + ".class"
                # Object.<init> and the final rawData write must run in the actual Java constructor.
                prefix = bytes.fromhex("2a b7 0010 2a 2b b5 0012") if simple == data_class else b""
                active = {("exactTest", "(III)D"): (PREFIX + "utils/Utils", "COMPARE_STRINGS_NULLS_FIRST", "Ljava/util/Comparator;")} if simple == "ExcessHet" else None
                data, added = rewrite(stock.read(path), owner, mapped, OWNER, prefix, active_fields=active)
                write_entry(overlay, path, data)
                methods.extend(added)
            write_entry(overlay, genotype_abi.ACCESS+".class",genotype_abi.accessors(OWNER))
            path=genotype_abi.COUNTS+".class"
            data,_=genotype_abi.count_class(stock.read(path),OWNER,count_fields)
            write_entry(overlay,path,data)
            owner=PREFIX+"utils/GenotypeUtils"
            path=owner+".class"
            desc="("+excess_abi.VARIANT+excess_abi.GENOTYPES+"Z)"+excess_abi.COUNTS
            genotype = "Lhtsjdk/variant/variantcontext/Genotype;"
            targets = {
                ("computeDiploidGenotypeCounts", desc): genotype_abi.balanced_counts,
                ("makeApproximateDiploidLog10LikelihoodsFromGQ", "(" + genotype + "I)[D"): genotype_abi.approximate_diploid,
            }
            data, added = rewrite(stock.read(path), owner, targets, OWNER,
                                  extra_methods=(heterozygosity_abi.hom_var_scale,))
            write_entry(overlay,path,data)
            methods.extend(added)
            for path, data in heterozygosity_abi.compile_adapter(stage,stage/runtime).items():
                write_entry(overlay, path, data)
            owner=heterozygosity_abi.OWNER
            path=owner+".class"
            data,_=rewrite(stock.read(path),owner,{("doGenotypeCalculations","()V"):heterozygosity_abi.normalizer},OWNER)
            write_entry(overlay,path,data)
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
            owner = PREFIX + "tools/walkers/contamination/GetPileupSummaries"
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner, pileup_summaries_abi.targets(), OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            path = "org/rugatk/bindings/ReadGroupAccess.class"
            write_entry(overlay, path, (stage / path).read_bytes())
            for owner, mapped in pileup_counts_abi.targets().items():
                path = owner + ".class"
                data, added = rewrite(stock.read(path), owner, mapped, OWNER)
                write_entry(overlay, path, data)
                methods.extend(added)
            owner = PREFIX + "tools/walkers/mutect/filtering/ContaminationFilter"
            path = owner + ".class"
            mapped = {("lambda$calculateErrorProbabilityForAlleles$7", "([D[DI[ID[D[D[D[DI)V"):
                      contamination_filter_abi.likelihoods}
            data, added = rewrite(stock.read(path), owner, mapped, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            exact = PREFIX + "utils/FisherExactTest"
            path = exact + ".class"
            data, added = rewrite(stock.read(path), exact, {
                ("twoSidedPValue", "([[I)D"): fisher_abi.exact,
            }, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            likelihoods = PREFIX + "utils/genotyper/AlleleLikelihoods"
            data, added = rewrite(stock.read(likelihoods + ".class"), likelihoods,
                                  {("evidenceCount", "()I"): coverage_abi.count}, OWNER)
            write_entry(overlay, likelihoods + ".class", data)
            methods.extend(added)
            write_entry(overlay, mq_zero_abi.HOLDER + ".class", mq_zero_abi.predicate_holder(OWNER))
            read_utils = PREFIX + "utils/read/ReadUtils"
            offsets = "(ILhtsjdk/samtools/Cigar;I)L" + base_quality_abi.PAIR + ";"
            read_targets = {
                ("getSamplesFromHeader", "(Lhtsjdk/samtools/SAMFileHeader;)Ljava/util/Set;"):
                    pileup_summaries_abi.sample_names,
                ("getReadBaseQualityAtReferenceCoordinate", "(" + read + "I)Ljava/util/Optional;"):
                    base_quality_abi.quality_at,
                ("getReadIndexForReferenceCoordinate", offsets): base_quality_abi.index,
            }
            data, added = rewrite(stock.read(read_utils + ".class"), read_utils, read_targets, OWNER)
            write_entry(overlay, read_utils + ".class", data)
            methods.extend(added)
            math = PREFIX + "utils/MathUtils"
            data, added = rewrite(stock.read(math + ".class"), math, {("median", "([I)I"): mmq_abi.median}, OWNER)
            write_entry(overlay, math + ".class", data)
            methods.extend(added)
            owner = PREFIX + "utils/tsv/TableUtils"
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner, {("checkMandatoryColumns", table_abi.SIGNATURE): table_abi.check_mandatory}, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            owner = PREFIX + "utils/Dirichlet"
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner, dirichlet_abi.targets(), OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            owner = PREFIX + "tools/walkers/genotyper/FRDBQDUtils"
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner, frdbqd_abi.targets(), OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            allele_class = allele_data_abi.OWNER + ".class"
            data, added = allele_data_abi.rewrite_class(stock.read(allele_class), OWNER, constructor_actions)
            write_entry(overlay, allele_class, data)
            methods.extend(added)
            write_entry(overlay, raw_abi.OWNER + ".class", raw_abi.accessors())
            owner = PREFIX + "tools/walkers/contamination/CalculateContamination"
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner,
                                  {("doWork", "()Ljava/lang/Object;"): ("calculateContamination", 116)}, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            classes = stage / "contamination-abi"
            classes.mkdir()
            subprocess.run(["javac", "--release", "17", "-cp", str(stage / runtime), "-d",
                            str(classes), str(HERE / "contamination/ContaminationBindings.java")], check=True)
            for compiled in sorted(classes.rglob("*.class")):
                write_entry(overlay, compiled.relative_to(classes).as_posix(), compiled.read_bytes())
            owner = PREFIX + "tools/walkers/variantutils/LeftAlignAndTrimVariants"
            path = owner + ".class"
            apply = ("(Lhtsjdk/variant/variantcontext/VariantContext;L" + PREFIX + "engine/ReadsContext;L" +
                     PREFIX + "engine/ReferenceContext;L" + PREFIX + "engine/FeatureContext;)V")
            mapped = {
                ("onTraversalStart", "()V"): ("leftAlignStart", 179),
                ("createVCFHeaderLineList", "(Ljava/util/Map;)Ljava/util/Set;"): ("leftAlignHeader", 195),
                ("apply", apply): ("leftAlignApply", 217),
                ("requiresReference", "()Z"): ("leftAlignReference", 249),
                ("onTraversalSuccess", "()Ljava/lang/Object;"): ("leftAlignSuccess", 259),
                ("closeTool", "()V"): ("leftAlignClose", 267),
            }
            # Resolve the released invokedynamic in its original declaring class and loader.
            # The typed field accessor retains getstatic and the enum's original initialization point.
            accessors = []
            def bind_apply(pool, content, source_owner, native_owner):
                bytecode = content[8:8 + int.from_bytes(content[4:8], "big")]
                factory = bytecode[14:19]
                best_match = bytecode[43:46]
                if factory != bytes.fromhex("ba01030000") or best_match != bytes.fromhex("b20113"):
                    raise ValueError("Unexpected allele predicate or genotype assignment in the locked release")
                def accessor(name, desc, instructions, line):
                    def emit(pool):
                        flags = 0x100a  # private static synthetic
                        return (u2(flags) + u2(pool.utf(name)) + u2(pool.utf(desc)) + u2(1)
                                + code(pool, instructions + b"\xb0", 0, 1, line))
                    return emit
                accessors.append(accessor("rugatkAlleleFractionPredicate",
                                          "()Ljava/util/function/Predicate;", factory, 218))
                accessors.append(accessor("rugatkBestMatch",
                                          "()L" + PREFIX + "tools/walkers/genotyper/GenotypeAssignmentMethod;",
                                          best_match, 221))
                def next_info_key(pool):
                    name = pool.utf("rugatkNextInfoKey")
                    desc = pool.utf("(Ljava/util/Iterator;)Ljava/lang/String;")
                    signature = pool.add(12, u2(pool.utf("next")) + u2(pool.utf("()Ljava/lang/Object;")))
                    method = pool.add(11, u2(pool.clazz("java/util/Iterator")) + u2(signature))
                    # Reproduce the erased enhanced-for checkcast before exposing the key to JNI.
                    instructions = (b"\x2a\xb9" + u2(method) + b"\x01\x00\xc0"
                                    + u2(pool.clazz("java/lang/String")) + b"\xb0")
                    return u2(0x100a) + u2(name) + u2(desc) + u2(1) + code(pool, instructions, 1, 1)
                accessors.append(next_info_key)
                return left_align_abi.apply(pool, content, source_owner, native_owner)
            mapped["apply", apply] = bind_apply
            mapped["lambda$apply$0", "(Lhtsjdk/variant/variantcontext/Genotype;)Z"] = ("leftAlignHasAF", 218)
            data, added = rewrite(stock.read(path), owner, mapped, OWNER, extra_methods=accessors)
            write_entry(overlay, left_align_abi.capability_name(owner) + ".class",
                        left_align_abi.capability_class(owner, OWNER))
            write_entry(overlay, path, data)
            methods.extend(added)
            owner = PREFIX + "utils/MannWhitneyU"
            which = f"L{owner}$TestType;"
            targets = {("calculateZ", f"(DIID{which})D"): ("mwZ", 327)}
            path = owner + ".class"
            data, added = rewrite(stock.read(path), owner, targets, OWNER)
            write_entry(overlay, path, data)
            methods.extend(added)
            write_entry(overlay, OWNER + ".class", bridge(methods, OWNER, "rugatk.annotations.library"))
            read_orientation_abi.install(stock, stage / "gatk-rust-read-orientation.jar")
        with zipfile.ZipFile(stage / runtime) as stock, zipfile.ZipFile(stage / "gatk-rust-annotations.jar") as annotations:
            mutect_filters_abi.install(stock, stage / "gatk-rust-mutect-filters.jar", annotations)
        shutil.copy2(cargo / "release" / name, stage / name)
        for filename in (runtime, name, "gatk-rust-annotations.jar", "gatk-rust-read-orientation.jar", "gatk-rust-mutect-filters.jar"):
            (stage / filename).replace(output / filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gatk-jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    install(args.gatk_jar.resolve(), args.out.resolve())
