# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). Rust sources follow the upstream package directories and class names. Run `gatk-rs --list` for the commands with a Rust implementation.

With only the standalone release installed in `target/jvm-free/release`, use `python3 gatk --list` to list local commands by group. If a JAR, wrapper, or another backend is installed, select the standalone release explicitly with `RUGATK_BACKEND=jvm-free python3 gatk --list`. For a plain list of command names use `gatk-rs --list`. The list describes the local implementation and covers a subset of GATK options.

`DetermineGermlineContigPloidy`, `GermlineCNVCaller` and `PostprocessGermlineCNVCalls` use the original GATK Python resources and require a compatible Python environment with gcnvkernel 0.9. Their help text comes from GATK 4.7.0.0 and includes options that are still being ported. Support for HaplotypeCaller assembly regions and structural variant k-mers is at the library level.

## Source correspondence

For a ported Java class, replace `src/main/java` with `src/main/rust` and `.java` with `.rs`. Keep the package path, file stem and capitalization. Preserve upstream method names, including acronyms such as `BaseUtils.basesToIUPAC`. For overloads, use the Java parameter types to identify each Rust implementation in its source comment. Constructors use `new` and Rust trait methods follow the trait signature. Existing Rust aliases can name the same implementation. CLI options and external file formats retain their upstream spelling. Some earlier ports still use Rust-style names.

The native `IndexFeatureFile` command supports local paths and the default codecs in the pinned release. The standalone build uses RuHTSJDK index creators and writers. The JNI worker uses the original HTSJDK. The Rust GATK codecs implement the feature locations consumed when building an index.

The Rust backend includes the `ReblockGVCF` command. The library implements parts of HaplotypeCaller, including assembly, read realignment, PairHMM likelihoods, DRAGstr scoring and per-event genotyping. The complete HaplotypeCaller command is still under development. Build the bridge to extract the pinned third-party classes and native libraries from GATK 4.7.0.0.

## Build and run

### Local commands without a JVM

On Linux x86-64, use a recent stable Rust toolchain with Rust 2024 support, a C toolchain and zlib development files. Install the two executables in the same directory. Run the compiled `gatk` launcher directly to avoid a Python or Java dependency at startup.

```sh
cargo build --release --locked --target-dir target/jvm-free --bins --lib \
  --no-default-features --features standalone
target/jvm-free/release/gatk --list
target/jvm-free/release/gatk-rs --list
```

The native launcher prints grouped help for `--list`. The engine prints plain command names. The launcher accepts a trusted native executable through `RUGATK_BIN`. Its `--dry-run` prints the command and arguments and omits the environment. Some individual commands still use Python, R or external programs as described below. The `standalone` feature includes native Picard commands, local workers, Apache bzip2 and the fast storage codecs. For a smaller engine and the existing Python launcher, use the following build.

```sh
cargo build --release --locked --target-dir target/jvm-free --bin gatk-rs \
  --no-default-features --features jvm-free,apache-bzip2,rugatk-genomicsdb/fast-deflate,rugatk-genomicsdb/fast-inflate
RUGATK_BACKEND=jvm-free python3 gatk --list
```

Add `native-picard` to the feature list to include the commands that RuPicard registers as native. Use `--bins --lib` in place of `--bin gatk-rs` to build the library and standalone workers, including `gatk-read-input` and `gatk-feature-index`. The default Cargo build retains JNI compatibility. Both preview features require `--no-default-features` and cannot be combined with JNI features.

Add `preview-file-tools` to the standalone feature list above to enable three commands still under validation.

- `HtsgetReader` downloads ordered blocks from an htsget service. Use trusted endpoints and tickets only. Unsupported ticket encodings can return exit code 69.
- `DownsampleByDuplicateSet` expects consecutive families sorted by numeric MI tag and writes SAM or BAM. Multiple unsorted inputs and CRAM output are unsupported.
- `ExampleMultiFeatureWalker` prints local VCF and interval list records in coordinate order. Interval queries require indexes. Other recognized codecs return exit code 69.

This backend runs local commands with selected options and has no Java fallback. Set `RUGATK_BIN` to select a different executable. The [GenomicsDB subset](GenomicsDB/README.md) covers new local germline workspaces with one or more interval partitions and joint genotyping. It uses Rust implementations of the storage and query operations.

Enable `htsjdk-libdeflate` as described below for the following seven commands. For local structural variant VCFs, use `SVAnnotate`, `SVStratify`, `SVCluster`, `GroupedSVCluster` and `SVConcordance`. `JointGermlineCNVSegmentation` supports local inputs with pedigree annotations. `FilterFuncotations` filters VCFs already annotated by Funcotator. `CollectF1R2Counts` produces count archives for `LearnReadOrientationModel`.

Enable `htsjdk-libdeflate` as described below to use `Funcotator` and `FuncotateSegments`. The local hg38 implementation supports GENCODE v27. `Funcotator` writes VCF and accepts selected simpleXSV and indexed VCF data sources. Reannotation of existing FUNCOTATION fields is unavailable. `FuncotateSegments` writes annotated segments and a gene list in SEG mode. The Rust library also contains Mutect2 components. The full Mutect2 command is still in development.

`VCFComparator` compares actual and expected VCF or gVCF inputs. Use `--rscript-file` with `VariantRecalibrator` to generate plots. Add `--dont-run-rscript true` to save the script for later.

`TrainVariantAnnotationsModel` and `ScoreVariantAnnotations` support the isolation forest backend. Put `python` from a GATK 4.7.0.0 environment on `PATH`. The original Python script uses h5py, scikit-learn, NumPy and dill. For calibration, RuGATK uses the Hipparchus 2.0 routines ported in RuPicard. Score formatting follows Java 17 US-locale conventions for one double.

The Rust library includes local assembly-region traversal, read and interval partitions, SAM serialization, and the first pass of structural variant evidence collection. Read-name grouping for local assembly remains unavailable.

The standalone build includes local flow read commands, `FastaAlternateReferenceMaker` and `HaplotypeBasedVariantRecaller` for selected inputs. `NVScoreVariants` uses the original script and model weights and requires Python 3 with the GATK 4.7.0.0 `scorevariants` environment.

Plotting commands such as `PlotDenoisedCopyRatios`, `PlotModeledSegments` and `AlleleFrequencyQC` require `Rscript` and the R packages used by GATK 4.7.0.0. Put these on `PATH` when requesting plots.

Commands ending in `Spark` run locally. Cluster execution is unavailable. `CreateReadCountPanelOfNormals` supports zero eigensamples or a single retained sample, with up to 253 HDF5 chunks. The `apache-bzip2` feature uses RuPicard's port of the Commons Compress 1.26.2 writer for CRAM output.

The local Spark commands cover selected inputs and options, including `CalcMetadataSpark`, `CompareDuplicatesSpark` and `PileupSpark`. Duplicate marking requires one local input partition. `ExtractSVEvidenceSpark` supports multiple local BAM partitions and may reopen large BAM files to bound memory use. Local Pileup supports indexed VCF metadata. For BwaMemIndexImageCreator, add the bwa-index feature and set RUGATK_BWA_LIB to the absolute path of libbwa.Linux.so from gatk-bwamem-jni 1.0.4 in the GATK 4.7.0.0 release.

On Linux x86-64, `BwaSpark` and `BwaAndMarkDuplicatesPipelineSpark` use the same library with `bwa-index` and `htsjdk-libdeflate` enabled. Local execution supports BAM splits with or without an SBI sidecar and multiple output reducers. Use queryname-sorted input for paired reads. Set `RUGATK_BWA_INDEX_SHA256` to the SHA-256 recorded when a trusted producer built the exact index image with gatk-bwamem-jni 1.0.4. The native reader trusts the image contents, so do not derive this setting from an untrusted download. The CLI verifies a sealed in-memory copy before opening it. Allow additional memory for the image.

Local Spark read output uses the Hadoop umask (default `022`). Set `--conf spark.hadoop.fs.permissions.umask-mode=077` for private BAM files and indexes.

The optional `--no-default-features --features preview-cloud-tools` build adds two file transfer commands. Their help pages show the upstream options. `FuncotatorDataSourceDownloader` uses HTTPS to download one of four public GATK 4.7.0.0 archives to a local path and can verify SHA-256 with `--validate-integrity`. Automatic extraction, private objects, requester-pays billing and GCS retry settings are unavailable. A failed transfer can leave a partial file.

`ParallelCopyGCSDirectoryIntoHDFSSpark` provides chunked reads and ordered concatenation through the Rust library’s `run_with_filesystems` entry point. Applications supply `CloudStorage` and `HadoopFileSystem` implementations. The standalone CLI validates arguments and exits with status 69 when the transfer needs these providers.

For `CompareReferences` in `FULL_ALIGNMENT` mode, set `RUGATK_MUMMER_DIR` to the absolute directory containing `nucmer`, `delta-filter` and `show-snps` from the MUMmer 4.0.0rc1 distribution bundled with GATK 4.7.0.0.

For the GATK BGZF encoders, append `,htsjdk-libdeflate` to the feature list and set `GKL_DIR` to a directory containing these two files. The build and the Rust loader check their SHA-256 digests.

* `libgkl_compression.so` from `com/intel/gkl/native/` in the GATK 4.7.0.0 local JAR
* `libjlibdeflate.so` from `native/linux-x86_64/` in the same JAR

Keep the two shared libraries beside the executable or in the original build directory specified by `GKL_DIR`. On x86-64 GNU/Linux the basic build of `FastaReferenceMaker` and `gatk-reference-output` can also use the pinned `libgkl_compression.so` beside the executable. Without this library the basic build uses RuHTSJDK’s default encoder. Compressed bytes, size and offsets in the associated `.gzi` can then differ from GATK.

### Java compatibility backend

Use a Rust toolchain and JDK 17. Set `GATK_LOCAL_JAR` to the absolute path of the official local jar from the [GATK release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).

```sh
cargo build --release --locked
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk CountReads -I reads.bam
target/release/gatk-rs --list
```

Set `RUGATK_BACKEND=stock` to use the official launcher’s JAR and wrapper lookup. For `FilterMutectCalls`, `RUGATK_BACKEND=upstream` also supports older installations that keep the original release JAR only in the annotation runtime directory.

With the annotation runtime installed, the Python launcher uses Rust methods in local `GetPileupSummaries`, `CalculateContamination` and `CollectF1R2Counts`. Local `SelectVariants` uses the Rust allele-count reorder when `--keep-original-ac` appears on the command line. Calls without that option on the command line use the official release, including calls that supply it through an arguments file. Set `RUGATK_BACKEND=rust` or `RUGATK_BACKEND=annotations` to explicitly select the installed integration. Other commands default to upstream GATK. Select that path with the pinned release for jobs requiring upstream behavior across all inputs. The Rust commands implement selected options. They read inputs with the original HTSJDK 5.0.0 on Java 17. The FASTA workers `gatk-reference-input` and `gatk-reference-output` use RuHTSJDK for local dictionary, slice and write operations. Build both with `--no-default-features --features jvm-free` for native `CountBasesInReference` and `CompareIntervalLists` dispatch. The compatibility build retains the JVM for the two tool entry points. `CountBasesInReference` applies its Rust interval traversal and base counts to the indexed reference. `CountVariants` uses `gatk-variant-input` to walk HTSJDK variant records and query indexed intervals. Install the helpers and generated dependency JARs beside `gatk-rs`. The four read commands access HTSJDK records directly through JNI. BAM and CRAM use the GKL and jlibdeflate libraries from the same release. Set `RUGATK_READ_HTSJDK_DIR` when installing the read dependencies separately.

### Flow-based reads

Enable `jdk-math` for both flow commands. Rebuild the bridge to install the pinned JARs and help text beside `gatk-rs` and `gatk-variant-input`.

```sh
cargo build --release --locked --features jdk-math
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk FlowPairHMMAlignReadsToHaplotypes --help
RUGATK_BACKEND=rust python3 gatk AddFlowSNVQuality --help
```

### Locus and contamination tools

Use `RUGATK_BACKEND=rust` with the Python launcher or run `gatk-rs` directly for `GetNormalArtifactData`, `GetPileupSummaries` and `CalculateContamination`. Rebuild the bridge archives to install their command help. The Rust implementations call the pinned HTSJDK and Commons Math libraries. The assembly region and allelic count APIs cover individual operations and do not provide complete command-line tools.

### Variant counting

`CountVariants` and `CountFalsePositives` use Rust traversal code with the HTSJDK variant reader from the GATK release. `CountFalsePositives` writes a table of passing records, splitting pure indels from the other records and reporting both rates per megabase of selected intervals.

```sh
RUGATK_BACKEND=rust python3 gatk CountVariants -V variants.vcf.gz -L intervals.interval_list -O count.txt
RUGATK_BACKEND=rust python3 gatk CountFalsePositives -V variants.vcf.gz -R reference.fasta -L intervals.interval_list -O rates.tsv
```

The Rust counting commands declare their supported arguments and use release copies of Barclay and jopt-simple to parse them. On Unix, they forward argument bytes to JDK 17 for decoding in the current locale. The bridge build extracts the parser dependencies and packages the two tools’ English help and usage text generated by the pinned release. `CountFalsePositives` also loads the release copy of OpenCSV. Install these JARs with the other generated dependencies beside `gatk-variant-input`.

The Rust library implements the scalar PairHMM recurrence, Smith–Waterman alignment and genotype enumeration. PairHMM requires the `jdk-math` feature and uses `java.lang.Math` through JNI. Rust computes genotype ranks and applies the original operation order. The library evaluates genotype arithmetic directly in Rust. The standalone `gatk-genotype-math` binary still accepts the line protocol for callers that use it independently. It needs neither a JVM nor a Commons Math JAR. Other compatibility commands still require the original dependencies, including Commons Math 3.5. The optional hybrid caller runs Rust Smith–Waterman inside upstream HaplotypeCaller. [Hybrid caller usage](integrations/smithwaterman-jni/README.md)

`AnnotateVcfWithExpectedAlleleFraction` reads the sample mixing fractions table and computes `AF_EXP` in Rust. Use `RUGATK_BACKEND=rust` with the usual `-V`, `--mixing-fractions` and `-O` arguments.

### Variant annotations

The Python launcher runs `FilterMutectCalls` with the original release JAR to preserve the sensitivity written to the filtering statistics table. The Rust library contains independently callable filtering kernels.

The local annotation backend runs the Rust implementations of `ChromosomeCounts`, `SampleList` and `GenotypeSummaries` inside the GATK 4.7.0.0 traversal. It uses the release versions of HTSJDK and Commons Math. It also runs the per-read mapping quality method of `MappingQualityRankSumTest` in `HaplotypeCaller`. The same runtime uses Rust to combine `RawGtCount` values in `CombineGVCFs`. The allele data interface preserves public GATK objects and the original HTSJDK alleles. Build the runtime once, then pass the usual GATK arguments.

```sh
python3 integrations/annotations-jni/build.py --gatk-jar "$GATK_LOCAL_JAR" --out target/annotations
RUGATK_BACKEND=annotations python3 ./gatk VariantAnnotator -V input.vcf.gz -O annotated.vcf.gz \
    -A ChromosomeCounts -A SampleList -A GenotypeSummaries
```

Set `RUGATK_ANNOTATIONS_DIR` when installing the runtime in another directory.

### Base quality recalibration

The local BQSR backend runs Rust covariate and quality calculations in `BaseRecalibrator` and `ApplyBQSR`. Traversal, BAQ, recalibration table updates and report generation still use the pinned GATK release. [Build and run the BQSR backend](integrations/bqsr-jni/README.md)
