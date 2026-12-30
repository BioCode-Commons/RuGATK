# BWA without Java or JNI

`librugatk_bwa.so` preserves the BWA implementation and index-image format used by GATK 4.7.0.0. The build compiles BWA's C files and the pure C image/alignment codec. It excludes the translation unit that includes `jni.h`, all Java sources, Gradle and the JNI exports. No JDK, JAR or Java process is used to build or run this library.

## Fixed sources

| Component | Repository | Commit |
|---|---|---|
| BWA implementation | https://github.com/lh3/bwa | `cb950614ce7217788780b9a8d445c64cd4d8f62e` |
| C image/alignment codec | https://github.com/broadinstitute/gatk-bwamem-jni | `b047bc288ad10560c113ff2a4b6e51642b431d46` (1.0.4) |

Only `src/main/c/jnibwa.c`, `src/main/c/jnibwa.h` and `LICENSE` are extracted from the second repository. Despite the historical filename, these two C files do not include or call JNI. `symbol_names.h` renames their plain C entry points to `rugatk_bwa_*`; it also renames the two BWA entry points needed by Rust. The BWA algorithms, image layout and alignment codec remain unchanged.

`source-archives.sha256` verifies both committed source archives. The build ignores checkout modifications and Git replacement objects. `native_abi.c` checks the integer/pointer widths, function signatures and `mem_opt_t` layout used by Rust. A linker export map restricts the dynamic ABI to exactly seven functions. The build then checks exports, dynamic dependencies and the exact release binary digest and size before installing anything.

## Build

Use x86-64 GNU/Linux, Git, Bash, GCC, binutils and the zlib development headers. The pinned build was produced twice, with identical bytes, using GCC `15.2.0-16ubuntu1` and GNU binutils `2.46` on Sphere. Other toolchain versions can produce different bytes; the script rejects those builds instead of changing the runtime pin.

```sh
git clone https://github.com/lh3/bwa.git target/bwa-source
git clone https://github.com/broadinstitute/gatk-bwamem-jni.git target/bwa-codec-source
integrations/bwa/build-native.sh target/bwa-codec-source target/bwa-source target/release

# Optional only when the library is installed separately from gatk-rs:
# export RUGATK_BWA_LIB="/absolute/path/to/librugatk_bwa.so"
```

The installed file is 217104 bytes, with SHA-256:

```text
f3d682bd708d62faad19f5066aa7906176b3d0a938300ccf5338573cf47225ec
```

`release.rs` is shared by the build checker and the Rust runtime. By default the runtime looks beside `gatk-rs`. An explicit absolute `RUGATK_BWA_LIB` selects a separate installation; it must pass the same pin. The runtime still verifies the size and SHA-256 of the opened file before loading it through its file descriptor. It accepts no fallback to the old JNI-containing library. Keep the installed `licenses/BWA` directory with distributed binaries. Dynamic dependencies are `libm.so.6`, `libz.so.1` and `libc.so.6`; the release has no JVM dependency.

Existing trusted BWA 1.0.4 image files remain compatible. Continue to set `RUGATK_BWA_INDEX_SHA256` from the trusted producer of the exact image. The sealed-snapshot and image-digest checks in the Rust reader are unchanged.

## Functional differential check

`differential.py` uses Python's standard-library `ctypes` to compare the old C ABI and the new library. It requires the old library only as a test oracle; it never starts Java. It checks three valid reference sets, the five index files, default options, contig names, and decoded single-end/paired-end alignment records. Each library reads images made by both libraries, including multithreaded and non-default-option scenarios.

```sh
python3 integrations/bwa/differential.py \
  --original-library /path/to/original/libbwa.Linux.so \
  --new-library target/release/librugatk_bwa.so \
  --upstream-reference /path/to/bwa-codec-source/src/test/resources/ref.fa \
  --output /path/to/new-test-output-directory
```

Image files contain serialized process-address fields, and the C alignment buffers have unused padding. The test compares index-file content and decoded results, and cross-loads both image producers; it does not claim raw image files or unused padding are byte-identical. This bounded C ABI check is separate from full RuGATK command acceptance on sequencing datasets.
