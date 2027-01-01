# RuGATK

RuGATK is a native Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). The command line covers a subset of the upstream tools, inputs and options. Both launchers run the Rust engine. They accept no Java runtime options and have no Java fallback.

The Linux x86-64 all-features build registers 308 of the 312 public GATK 4.7.0.0 tools. All 308 accept data requests. Coverage varies by tool and option.

## Using a Linux binary package

Keep the eight executables and the supplied compression library together.
From the unpacked directory, run `./gatk --version`, `./gatk --list` or
`./gatk-rs --list`. To use the launcher from another directory, add the
unpacked directory to `PATH`. No JDK, JAR or source checkout is required.
The package targets x86-64 GNU/Linux with system zlib and Zstandard
(`libzstd.so.1`, version 1.4.0 or later). See the runtime
requirements below for individual tools.

## Build and run

On x86-64 Linux, install stable Rust with support for the 2024 edition, a C toolchain, zlib development files and the Zstandard runtime. Run these commands from the repository root.

```sh
cargo build --locked --release --bins --lib
./target/release/gatk --list
./target/release/gatk-rs --list
```

The root Cargo workspace includes both local storage crates and uses one lockfile. The default build enables `standalone`. It includes the Rust launcher, the engine, local workers, native RuPicard commands, Apache bzip2 and the fast [GenomicsDB storage codecs](GenomicsDB/README.md#compression). RuPicard is included as a native source snapshot under `third_party/RuPicard`; its 710-file base comes from commit `8dccd9b704d9469a63f36fe22609107725d3767b`, with local changes for streaming I/O and command compatibility. The obsolete Java launcher and JVM/JAR configuration are excluded; [snapshot provenance](third_party/RuPicard/PROVENANCE.md) records the original foundation and current integration. Cargo pins RuHTSJDK to `f4ef52a7f3293ed61e0843fcb551f6720d46dd70`. Keep the executables together when installing them.

The compiled `gatk` launcher groups commands by category. `gatk-rs --list` prints plain command names. In a source checkout, `python3 gatk --list` runs `target/release/gatk-rs` relative to the checkout. For a custom Cargo target directory, set `RUGATK_BIN` to the absolute path of the built engine. The compiled launcher works without Python. Some individual commands still run external scripts. Set `RUGATK_BIN` only to select a trusted native `gatk-rs` executable. The launcher's `--dry-run` prints the command and arguments without the environment.

## Command coverage

Use `./target/release/gatk --list` to see the commands registered in your build. Registration alone does not establish parity with GATK. Some help pages reproduce upstream text and may describe options that are still being ported. Certain commands also need the native libraries, external programs or script runtimes described below.

- The `gkl-bgzf` feature enables native `ReblockGVCF` for local, single-sample GVCFs. Some annotations and combinations of arguments still require validation.
- HaplotypeCaller supports local assembly and selected gVCF workflows. FilterMutectCalls has native data processing. Both still have open coverage gaps.
- FindBreakpointEvidenceSpark supports local interval and default recruitment with native BWA on Linux x86-64. Evidence directory output remains unavailable.
- StructuralVariationDiscoveryPipelineSpark links the native assembly stage to variant discovery, evidence annotation and VCF writing on Linux x86-64 with `bwa-index` and `gkl-bgzf`. Its optional outputs and error paths still need coverage.
- Mutect2 supports tumor-only, paired tumor and normal, mitochondrial, and Flow calling. Available outputs include VCF, BAM, orientation counts, and Permutect data. The default Permutect downsampling can select different reads across runs. Exhaustive option coverage remains open.
- LocalAssembler processes paired reads in local intervals, writes GFA 2.0 and FASTA, and supports traversal and scaffold limits. The native implementation uses a deterministic traversal order modeled on GATK 4.7.0.0 running on Temurin 17 with a fixed local host mapping. Upstream uses object identity when traversing the graph. Even repeated GATK runs can select or order paths differently, so a single run may give a different set of sequences. RuGATK needs no JVM or host lookup for this ordering.
- AnalyzeSaturationMutagenesis, PathSeqBwaSpark, PathSeqFilterSpark and PathSeqPipelineSpark remain unregistered.
- The default `native-picard` feature includes `IlluminaBasecallsToFastq`, `IlluminaBasecallsToSam`, and `BaitDesigner` from RuPicard. Their full end-to-end behavior through RuGATK still needs validation.
- `GenomicsDBImport` and `GenotypeGVCFs` support [selected local workspaces](GenomicsDB/README.md). `IndexFeatureFile` uses RuHTSJDK index writers for local paths and supported codecs.
- The supported Spark commands run locally. Cluster execution is unavailable. Local Spark read output uses the Hadoop umask, which defaults to `022`. Use `--conf spark.hadoop.fs.permissions.umask-mode=077` for private BAM files and indexes.

A few diagnostics retain the upstream wording for pipeline compatibility. References in those messages to JAR files, Java properties or `--java-options` do not enable a Java backend.

## Optional features

To compile every registered command on x86-64 GNU/Linux, build the library and all eight executables together.

```sh
cargo build --locked --release --all-features --bins --lib
```

Keep the executables in the same directory. Install the pinned [compression library](#compression) there for GKL compression. The expanded build includes preview commands and still requires the runtime components described below.

Add features to the default build with `--features`. For example, to include both preview groups, run the following command.

```sh
cargo build --locked --release --bins --lib --features preview-file-tools,preview-cloud-tools
```

- `preview-file-tools` adds `HtsgetReader`, `DownsampleByDuplicateSet` and `ExampleMultiFeatureWalker`. Use trusted htsget endpoints and tickets. Some input formats and output modes remain unsupported.
- `preview-cloud-tools` adds `FuncotatorDataSourceDownloader` for selected public HTTPS archives and `ParallelCopyGCSDirectoryIntoHDFSSpark`. The latter requires storage providers supplied through the library. Its CLI exits with code 69 if a transfer requires these providers.

### Compression

The default `apache-bzip2` feature uses RuPicard's port of the Commons Compress 1.26.2 writer for CRAM output. On x86-64 GNU/Linux, `FastaReferenceMaker` and `gatk-reference-output` can also load the pinned `librugatk_deflate.so` beside the executable. With RuHTSJDK's default encoder, compressed bytes, file size and offsets in the associated `.gzi` may differ from GATK.

The release library exports six C functions from the ISA-L and zlib sources in Intel GKL 0.9.1. It excludes the Java wrappers. Copy it and its license notices from the matching Linux package, or rebuild it from the pinned source revision. The build uses Git, Bash, GNU Make, patch, Autotools, Libtool, GCC, binutils and NASM. The release host runs Ubuntu 26.04 with GCC 15.2, binutils 2.46 and NASM 3.01. Other toolchains can produce different bytes. The script checks the ABI, exported symbols and pinned SHA-256 before installation.

```sh
git clone --depth 1 --branch 0.9.1 https://github.com/Intel-HLS/GKL.git target/GKL
integrations/gkl-bgzf/build-native.sh target/GKL "$PWD/target/release"
GKL_DIR="$PWD/target/release" cargo build --locked --release --bins --lib --features htsjdk-libdeflate
```

This feature enables `gkl-bgzf` and additional commands including `SelectVariants`, `VariantAnnotator` and `AlleleFrequencyQC`. Cargo verifies a configured library without embedding its directory. The loader checks beside the executable first and verifies the library's SHA-256 digest before loading it. If the adjacent file is absent, the expanded build reads `GKL_DIR` at runtime. Use an absolute directory for this variable. With `--use-jdk-deflater true`, the BGZF writer uses the same statically linked libdeflate as the RuHTSJDK reader.

### BWA and other native programs

On x86-64 Linux, `BwaMemIndexImageCreator` requires `bwa-index`. For `BwaSpark` and `BwaAndMarkDuplicatesPipelineSpark`, build with `--features bwa-index,htsjdk-libdeflate` and the GKL library described above. Keep the pinned `librugatk_bwa.so` beside `gatk-rs`; this is the default lookup path. To use a separate installation, optionally set `RUGATK_BWA_LIB` to its absolute path. Build it with [`integrations/bwa/build-native.sh`](integrations/bwa/README.md) from the fixed BWA C sources and the 1.0.4 pure C image codec. This library has seven C entry points and contains no JNI wrapper. Its build, package and runtime need no JDK, JAR, `jni.h` or Java process. The old `libbwa.Linux.so` is not accepted by the runtime.

Set `RUGATK_BWA_INDEX_SHA256` to the digest recorded by the trusted producer of the exact index image. A checksum computed from an untrusted download cannot establish its origin. The reader verifies a sealed in-memory copy and needs extra memory for that copy.

`CompareReferences` in `FULL_ALIGNMENT` mode requires `RUGATK_MUMMER_DIR` to point to the directory containing `nucmer`, `delta-filter` and `show-snps` from MUMmer 4.0.0rc1.

## Script runtimes

Some commands run original GATK scripts. Install the corresponding GATK 4.7.0.0 environment and put the required interpreters on `PATH`.

- `DetermineGermlineContigPloidy`, `GermlineCNVCaller` and `PostprocessGermlineCNVCalls` require Python with gcnvkernel 0.9.
- `NVScoreVariants` uses the original model weights and the Python 3 `scorevariants` environment. Make both `python` and `python3` available in that environment.
- `TrainVariantAnnotationsModel` and `ScoreVariantAnnotations` use Python with h5py, scikit-learn, NumPy and dill for the isolation forest backend.
- `PlotDenoisedCopyRatios`, `PlotModeledSegments`, `AlleleFrequencyQC` and selected metrics plots require `Rscript` and the upstream R packages. `AnalyzeCovariates` can write CSV alone. `VariantRecalibrator` can save a script without executing it when both `--rscript-file` and `--dont-run-rscript true` are set.

## Source correspondence

A matching source path does not guarantee that every overload, option or error case has been ported. To locate a ported class, replace `src/main/java` with `src/main/rust` and `.java` with `.rs`. Keep the package path, file stem, capitalization and upstream method names. Identify overloads in source comments by their upstream parameter types. Constructors use `new` and trait methods follow Rust trait signatures. Some earlier ports use Rust-style names.

## Checking a native installation

The native distribution contains no Java launcher, JVM/JRE, JAR, or JNI entry
points. Official GATK belongs to a separate differential-test environment.
After assembling a Linux package, check its files and ELF dependencies:

```sh
python3 scripts/check-native-package.py /absolute/path/to/package --require-bwa
```

The audit requires `readelf` and `nm` from binutils. They and Python are audit
tools, not requirements of the compiled `gatk` launcher. Keep the source
review and actual-data process traces with this package audit: `DT_NEEDED`
alone does not enumerate static libraries or every runtime-loaded module.
