# FermiLite native adapter

The Linux x86-64 build with the existing bwa-index feature compiles the in-memory C implementation from [lh3/fermi-lite at 5626381](https://github.com/lh3/fermi-lite/tree/562638112b7992f4d7a243ccd9ab2b3bd08c6b08). The [upstream 1.2.0 build recipe](https://github.com/broadinstitute/gatk-fermilite-jni/blob/1.2.0/src/main/c/Makefile) pins that exact revision. The native sources retain the upstream [MIT license](LICENSE.txt). Build inputs are listed in [sources.sha256](sources.sha256). A C compiler and an archiver are required. CC and AR may name those executables.

The selected sources omit the example executable and kseq.h. In bseq.c only the two in-memory sequence operations remain. The unused zlib and kseq declarations are omitted from mag.c and rope.c. No additional compression library is linked by this integration. The native build uses neither the upstream language bindings nor their packaged binary.

The C bridge takes owned copies of the read data, passes them to the assembler and decodes C bit fields. Rust copies each returned sequence, raw coverage byte array and edge in order before releasing the allocation. Graph operations run in Rust. The caller authenticates the alignment image against RUGATK_BWA_INDEX_SHA256 and uses the pinned [native BWA library](../bwa/README.md).
