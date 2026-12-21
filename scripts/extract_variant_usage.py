"""Build the counting tools' CLI documentation from the pinned release."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

from release_jar import build_locked_archive, write_entry


def write_usage(release, archive, tools=("CountFalsePositives", "CountVariants", "ValidateVariants", "VariantsToTable", "UpdateVCFSequenceDictionary", "RemoveNearbyIndels", "AnnotateVcfWithExpectedAlleleFraction", "NuMTFilterTool", "MTLowHeteroplasmyFilterTool", "FilterVariantTranches", "GatherTranches", "MergeMutectStats", "GatherNormalArtifactData", "CreateSomaticPanelOfNormals")):
    java_home = os.environ.get("JAVA_HOME")
    java = str(Path(java_home) / "bin/java") if java_home else "java"
    env = {k: v for k, v in os.environ.items()
           if k not in {"JAVA_TOOL_OPTIONS", "JDK_JAVA_OPTIONS", "_JAVA_OPTIONS", "CLASSPATH"}}
    env.update(LC_ALL="C")
    with tempfile.TemporaryDirectory() as directory:
        for tool in tools:
            command = [java, "-Duser.language=en", "-Duser.country=US", "-jar", str(release), tool]
            help_text = subprocess.run(command + ["--help"], cwd=directory, env=env, capture_output=True, check=True)
            missing = subprocess.run(command, cwd=directory, env=env, capture_output=True)
            marker = b"*" * 71 + b"\n\nA USER ERROR has occurred: "
            usage, separator, _ = missing.stderr.partition(marker)
            if missing.returncode != 1 or not separator or help_text.stdout != b"Tool returned:\n0\n":
                raise ValueError(f"Unexpected usage output for {tool}")
            write_entry(archive, f"rugatk/usage/{tool}.help", help_text.stderr)
            write_entry(archive, f"rugatk/usage/{tool}.usage", usage)
            if tool in ("AddFlowSNVQuality", "FlowPairHMMAlignReadsToHaplotypes"):
                hidden = subprocess.run(command + ["--showHidden", "true", "--help"],
                                        cwd=directory, env=env, capture_output=True, check=True)
                if hidden.stdout != help_text.stdout:
                    raise ValueError(f"Unexpected hidden help output for {tool}")
                write_entry(archive, f"rugatk/usage/{tool}.hidden", hidden.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--additional-tools", action="store_true")
    parser.add_argument("--genomicsdb-import", action="store_true")
    parser.add_argument("--reblock-gvcf", action="store_true")
    parser.add_argument("--learn-read-orientation-model", action="store_true")
    parser.add_argument("--haplotype-caller", action="store_true")
    parser.add_argument("--add-flow-snv-quality", action="store_true")
    parser.add_argument("--flow-pair-hmm-align", action="store_true")
    parser.add_argument("--genotype-gvcfs", action="store_true")
    parser.add_argument("--get-pileup-summaries", action="store_true")
    parser.add_argument("--calculate-contamination", action="store_true")
    parser.add_argument("--get-normal-artifact-data", action="store_true")
    args = parser.parse_args()
    release = args.release.resolve()
    if args.get_pileup_summaries:
        build_locked_archive(release, args.destination, "get-pileup-summaries-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("GetPileupSummaries",)))
    elif args.calculate_contamination:
        build_locked_archive(release, args.destination, "calculate-contamination-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("CalculateContamination",)))
    elif args.get_normal_artifact_data:
        build_locked_archive(release, args.destination, "get-normal-artifact-data-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("GetNormalArtifactData",)))
    elif args.reblock_gvcf:
        build_locked_archive(release, args.destination, "reblock-gvcf-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("ReblockGVCF",)))
    elif args.learn_read_orientation_model:
        build_locked_archive(release, args.destination, "learn-read-orientation-model-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("LearnReadOrientationModel",)))
    elif args.add_flow_snv_quality:
        build_locked_archive(release, args.destination, "add-flow-snv-quality-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("AddFlowSNVQuality",)))
    elif args.flow_pair_hmm_align:
        build_locked_archive(release, args.destination, "flow-pair-hmm-align-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("FlowPairHMMAlignReadsToHaplotypes",)))
    elif args.haplotype_caller:
        build_locked_archive(release, args.destination, "haplotype-caller-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("HaplotypeCaller",)))
    elif args.genotype_gvcfs:
        build_locked_archive(release, args.destination, "genotype-gvcfs-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("GenotypeGVCFs",)))
    elif args.genomicsdb_import:
        build_locked_archive(release, args.destination, "genomicsdb-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("GenomicsDBImport",)))
    elif args.additional_tools:
        build_locked_archive(release, args.destination, "additional-tool-usage.sha256",
                             lambda original, archive: write_usage(release, archive, ("CalculateAverageCombinedAnnotations", "SplitIntervals")))
    else:
        build_locked_archive(release, args.destination, "variant-usage.sha256",
                         lambda original, archive: write_usage(release, archive))
