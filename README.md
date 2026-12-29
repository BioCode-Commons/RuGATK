# RuGATK

RuGATK is a native Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). The command line covers a subset of the upstream tools, inputs and options. Both launchers run the Rust engine. They accept no Java runtime options and have no Java fallback.

## Build and run

On x86-64 Linux, install stable Rust with support for the 2024 edition, a C toolchain and zlib development files. Run these commands from the repository root.

```sh
cargo build --locked --release --bins --lib
./target/release/gatk --list
./target/release/gatk-rs --list
```

The default build enables `standalone`. It includes the Rust launcher, the engine, local workers, native RuPicard commands, Apache bzip2 and the fast [GenomicsDB storage codecs](GenomicsDB/README.md#compression). Cargo pins RuPicard and RuHTSJDK to specific Git revisions. Keep the executables together when installing them.

The compiled `gatk` launcher groups commands by category. `gatk-rs --list` prints plain command names. From the source tree, `python3 gatk --list` uses a thin Python wrapper for the same Rust engine. The compiled launcher works without Python. Some individual commands still run external scripts. Set `RUGATK_BIN` only to select a trusted native `gatk-rs` executable. The launcher's `--dry-run` prints the command and arguments without the environment.

## Command coverage

Use `./target/release/gatk --list` to see the commands registered in your build. Registration alone does not establish parity with GATK. Some help pages reproduce upstream text and may describe options that are still being ported. Certain commands also need the native libraries, external programs or script runtimes described below.

- The `gkl-bgzf` feature enables native `ReblockGVCF` for local, single-sample GVCFs. Some annotations and combinations of arguments still require validation.
- The full `HaplotypeCaller`, `Mutect2` and `FilterMutectCalls` commands remain unavailable.
- The default `native-picard` feature includes `IlluminaBasecallsToFastq` and `IlluminaBasecallsToSam` from RuPicard. Their end-to-end behavior through RuGATK still needs validation. `BaitDesigner` remains unavailable.
- `GenomicsDBImport` and `GenotypeGVCFs` support [selected local workspaces](GenomicsDB/README.md). `IndexFeatureFile` uses RuHTSJDK index writers for local paths and supported codecs.
- The supported Spark commands run locally. Cluster execution is unavailable. Local Spark read output uses the Hadoop umask, which defaults to `022`. Use `--conf spark.hadoop.fs.permissions.umask-mode=077` for private BAM files and indexes.

A few diagnostics retain the upstream wording for pipeline compatibility. References in those messages to JAR files, Java properties or `--java-options` do not enable a Java backend.

## Optional features

Add features to the default build with `--features`. For example, to include both preview groups, run the following command.

```sh
cargo build --locked --release --bins --lib --features preview-file-tools,preview-cloud-tools
```

- `preview-file-tools` adds `HtsgetReader`, `DownsampleByDuplicateSet` and `ExampleMultiFeatureWalker`. Use trusted htsget endpoints and tickets. Some input formats and output modes remain unsupported.
- `preview-cloud-tools` adds `FuncotatorDataSourceDownloader` for selected public HTTPS archives and `ParallelCopyGCSDirectoryIntoHDFSSpark`. The latter requires storage providers supplied through the library. Its CLI exits with code 69 if a transfer requires these providers.

### Compression

The default `apache-bzip2` feature uses RuPicard's port of the Commons Compress 1.26.2 writer for CRAM output. On x86-64 GNU/Linux, `FastaReferenceMaker` and `gatk-reference-output` can also load the pinned `libgkl_compression.so` beside the executable. With RuHTSJDK's default encoder, compressed bytes, file size and offsets in the associated `.gzi` may differ from GATK.

For the release BGZF encoders, set `GKL_DIR` to the absolute directory containing `libgkl_compression.so` from `com/intel/gkl/native/` in GATK 4.7.0.0.

```sh
cargo build --locked --release --bins --lib --features htsjdk-libdeflate
```

This feature enables `gkl-bgzf` and additional commands including `SelectVariants`, `VariantAnnotator` and `AlleleFrequencyQC`. The build and loader verify the GKL library's SHA-256 digest. Keep it beside the executables or in the original build location. With `--use-jdk-deflater true`, the BGZF writer uses the same statically linked libdeflate as the RuHTSJDK reader.

### BWA and other native programs

On x86-64 Linux, `BwaMemIndexImageCreator` requires `bwa-index`. For `BwaSpark` and `BwaAndMarkDuplicatesPipelineSpark`, build with `--features bwa-index,htsjdk-libdeflate` and the GKL library described above. Set `RUGATK_BWA_LIB` to the absolute path of `libbwa.Linux.so` from version 1.0.4 of the BWA-MEM bindings bundled with GATK 4.7.0.0.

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
