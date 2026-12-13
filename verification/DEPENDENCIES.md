# Dependencies for running, building and verifying RuGATK

The eight ported commands run their traversal and analysis in Rust. By default, they start Java 17 to read inputs with HTSJDK 5.0.0 from the official GATK 4.7.0.0 local jar. A worker can run that configuration with a Java 17 runtime, the Rust executable and two prebuilt jars. The Sphere comparisons used Temurin JDK 17. [Pinned upstream release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)

## Choose a runtime

| Invocation | Runtime dependencies |
| --- | --- |
| `python3 gatk Tool ...` | The Python launcher defaults to upstream GATK. A local upstream command uses Python 3, `java` on `PATH` and the official local jar. Spark, cloud, Python and R tools can require their own upstream environment. |
| `RUGATK_BACKEND=rust python3 gatk Tool ...` | Python 3 dispatches the arguments to `target/release/gatk-rs`, or to `RUGATK_BIN` if supplied. The chosen Rust I/O mode determines the remaining dependencies. |
| `gatk-rs Tool ...` | The direct binary entry point uses the HTSJDK adapter by default. Set `GATK_LOCAL_JAR` to the official local jar. Put `rugatk-htsjdk.jar` beside the executable or set `RUGATK_BRIDGE_JAR` to its path. `JAVA` can select the Java executable for the adapter. Python and the Java compiler are unnecessary for this invocation. |
| `RUGATK_IO=alternative gatk-rs Tool ...` | All eight ported commands can run without Java or Python. SAM/BAM use noodles, VCF uses the Rust reader and flate2, and indexed FASTA uses noodles. For CRAM, supply `samtools` on `PATH` and the matching indexed reference through `-R`. |
| `gatk-rs --list`, `--help`, `--version` | The Rust binary alone handles these top-level requests. |

The eight commands are **CountReads, CountBases, FlagStat, GetSampleName, CountVariants, VariantsToTable, FastaReferenceMaker and FastaAlternateReferenceMaker**. Select upstream execution for tools that still need it, including HaplotypeCaller, Mutect2 and GenotypeGVCFs. The inventory identifies each partial Rust port and its upstream origin. [Command inventory](tools.tsv)

On w2, each of the eight prebuilt Rust commands ran twice on the observed data with a restricted executable search path. The default run could launch only `java`. The alternative run could launch only `samtools`, with the GATK jar and JVM environment variables removed and `JAVA` set to a missing executable. The read tools used CRAM with the matching reference. For every command, stdout and output files matched the official jar, including both FASTA sidecars. A separate w2 check supplied a different jar to the default backend and confirmed that the SHA-256 guard rejected it.

The scalar genotype and Smith–Waterman library routines can run without Java. The scalar PairHMM library supports native elementary math and a separate `jdk-math` Cargo feature. Its JDK-backed entry point receives a JVM and calls `java.lang.Math.pow`, `log10` and `log1p` through JNI. That configuration needs a loadable matching JVM. Its production math calls have no dependency on GATK classes. The Java oracle used during development requires the release jar. [PairHMM library interface](../src/main/rust/org/broadinstitute/hellbender/utils/pairhmm/Log10PairHMM.rs)

## Build on Sphere

Build the Rust executable with Rust and Cargo using `cargo build --release --locked`. To build the Java adapter, use a JDK 17 with `javac` and `jar`, Bash, Python 3 and the official local jar. From the project root run `scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"`. The script compiles the adapters against that jar and produces `target/release/rugatk-htsjdk.jar`. Deploy the adapter and official jar together. Runtime reads go through a child JVM with both jars on its classpath. [Adapter build script](../scripts/build_htsjdk_bridge.sh) · [Runtime loader](../src/main/rust/bridge/htsjdk_io.rs)

The local jar SHA-256 is `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`. The build script verifies it before compiling the adapters. Each Rust process verifies it once before starting its first HTSJDK decoder. This pin identifies the released jar bytes. Record the Java vendor and build separately when reproducing floating-point results. The Rust crates and their locked versions are listed in the Cargo manifest and lockfile. [Cargo manifest](../Cargo.toml) · [Cargo lockfile](../Cargo.lock)

## Dependency inventory

On Sphere the pinned upstream Gradle wrapper resolved 55 direct implementation libraries and three version platforms. The upstream build applies five versioned external Gradle plugins. Test and test-utility configurations declare six dependency entries combined.

| Resolved upstream configuration | Distinct external modules | Jar artifacts |
| --- | ---: | ---: |
| `runtimeClasspath` | 377 | 380 |
| `testRuntimeClasspath` | 437 | 444 |

The configurations overlap. The inventory includes Picard 3.5.0, HTSJDK 5.0.0, GKL 0.9.1, Spark Core 3.5.0 and GenomicsDB 1.5.5. Gradle resolves the first graph for executing the upstream Java application and the second for its test suite. The published local jar packages upstream dependency classes together. A prebuilt RuGATK worker receives that jar as one classpath entry. The full inventory records Gradle declarations, exact resolved versions and artifact filenames. [Dependency inventory](java-dependencies.tsv) · [Pinned upstream Gradle configuration](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/build.gradle)

## Verification boundary and upgrades

HTSJDK supplies decoded alignment fields, variant and genotype fields, or indexed FASTA slices. Rust consumes those values to apply filters, count records, project tables and assemble sequences. Reusing the same decoder controls one source of variation. Agreement still depends on the Java-to-Rust transfer, Rust argument handling, algorithms and output formatting. The real-data tests compare the selected fields or output bytes, including FASTA indices and dictionaries. PairHMM checks raw binary64 results on the tested configuration. Source-to-source mappings and successful differential tests support a future proof. Whole-toolkit formal equivalence remains open. [Verification inputs and criteria](README.md) · [Source map](source-map.tsv)

### Revalidate a new GATK release on Sphere

1. Record the upstream tag, commit, local jar SHA-256, HTSJDK version and Java build. Review the changes to the corresponding upstream classes and command list. Update the explicit version, commit and checksum guards for the candidate baseline, including the adapter build, runtime loader and verification scripts.
2. From the new upstream checkout, set `RUGATK_DEPENDENCY_TSV` to an absolute output path and run `./gradlew -I /path/to/RuGATK/scripts/verification/dependencies.init.gradle ruGatkInventory`. Compare declared and transitive dependencies, then regenerate the source map and command inventory. [Gradle inventory task](../scripts/verification/dependencies.init.gradle) · [Source map generator](../scripts/verification/source_map.py) · [Tool inventory generator](../scripts/verification/tool_inventory.py)
3. Rebuild the adapter against the new jar and run `scripts/verification/check_commands.sh` with each of `RUGATK_IO=htsjdk` and `RUGATK_IO=alternative`. Run the scalar comparisons with the candidate Java oracle and record the input hashes, sample and interval, tool arguments, output differences and floating-point results. Investigate changes in the decoder, adapter or algorithm before updating expected results. [Reproduction commands and prerequisites](README.md)
