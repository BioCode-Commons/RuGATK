# RuGATK

RuGATK is an incremental Rust port of [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). Rust sources follow the upstream package directories and class names. Run `gatk-rs --list` for the commands with a Rust implementation.

## Source correspondence

For a ported Java class, replace `src/main/java` with `src/main/rust` and `.java` with `.rs`. Keep the package path, file stem and capitalization. Preserve upstream method names, including acronyms such as `BaseUtils.basesToIUPAC`. For overloads, use the Java parameter types to identify each Rust implementation in its source comment. Constructors use `new` and Rust trait methods follow the trait signature. Existing Rust aliases can name the same implementation. CLI options and external file formats retain their upstream spelling. Some earlier ports still use Rust-style names.

The native `IndexFeatureFile` command supports local paths and the default codecs in the pinned release. It uses the original HTSJDK index creators and writers. The Rust GATK codecs implement the feature locations consumed when building an index.

## Build and run

Use a Rust toolchain and JDK 17. Set `GATK_LOCAL_JAR` to the absolute path of the official local jar from the [GATK release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).

```sh
cargo build --release --locked
scripts/build_htsjdk_bridge.sh "$GATK_LOCAL_JAR"
RUGATK_BACKEND=rust python3 gatk CountReads -I reads.bam
target/release/gatk-rs --list
```

The Python launcher defaults to upstream GATK. Select that path with the pinned release for jobs requiring upstream behavior across all inputs. The Rust commands implement selected options. They read inputs with the original HTSJDK 5.0.0 on Java 17. The Rust helpers `gatk-reference-input` and `gatk-reference-output` call the original HTSJDK FASTA reader and writer. `CountBasesInReference` applies its Rust interval traversal and base counts to the indexed reference. `CountVariants` uses `gatk-variant-input` to walk HTSJDK variant records and query indexed intervals. Install the helpers and generated dependency JARs beside `gatk-rs`. The four read commands access HTSJDK records directly through JNI. BAM and CRAM use the GKL and jlibdeflate libraries from the same release. Set `RUGATK_READ_HTSJDK_DIR` when installing the read dependencies separately.

The Rust library implements the scalar PairHMM recurrence, Smith–Waterman alignment and genotype enumeration. PairHMM requires the `jdk-math` feature and uses `java.lang.Math` through JNI. Rust computes genotype ranks and applies the original operation order. For genotype calculations, set `JAVA_HOME` to JDK 17. The bridge build extracts Commons Math 3.5 classes and resources from the pinned GATK release beside the Rust worker. For a separate installation, set `RUGATK_COMMONS_MATH_DIR` to the destination directory and run `python3 scripts/extract_commons_math.py "$GATK_LOCAL_JAR" "$RUGATK_COMMONS_MATH_DIR"`. The Rust helper `gatk-genotype-math` verifies the JAR’s SHA-256 and calls its numerical primitives through JNI. Install the helper beside the calling executable or set `RUGATK_GENOTYPE_MATH_BIN` to its absolute path. The optional hybrid caller runs Rust Smith–Waterman inside upstream HaplotypeCaller. [Hybrid caller usage](integrations/smithwaterman-jni/README.md)
