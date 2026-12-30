# Complex variant interpretation and overlap removal

This increment adds native CpxVariantInterpreter operations and the clipping logic they require in ContigAlignmentsModifier. It computes query overlap, protects the first and last alignments, resolves internal overlap using strand and sequence dictionary order, handles terminal indels, and keeps the coordinate frames of the reference and the assembled contig separate. It groups contig evidence by complete canonical representation, fetches a single reference anchor per group and emits variant contexts with sorted contig names and flanking annotations.

All 54 library tests passed with all features enabled. Each of eight Sphere nodes ran a different set of synthetic sequences, interval coordinates, mapping qualities and alignment scores. Removing the case IDs and evidence names still leaves eight distinct input bodies. The isolated [GATK 4.7.0.0 reference](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8) ran alongside an independently built Rust probe. The native process traces had one executable per batch and no JVM or Java artifact activity.

| Operation | Successful returns | Expected rejections |
| --- | ---: | ---: |
| Clip a CIGAR and update both coordinate spans | 320 | 128 |
| Select the alignment that yields a read overlap | 128 | 24 |
| Preprocess contigs and annotate grouped variants | 304 | 56 |
| Total | 752 | 208 |

Each implementation produced 1,695,368 bytes of identical structured output. The grouped cases compared 528 evidence objects and 336 variant contexts. They include the post-clipping alignments, serialized evidence, full canonical representations, exact reference queries, alleles and typed INFO attributes. Negative tests cover invalid clipping lengths, skip or padding operations, containment, missing dictionary entries, empty alignments, malformed geometry and invalid reference bases.

The [validation record](validation.json) contains input, output, native trace, production source and binary digests. The debug and release replays use the same 960 cases and are counted once. Some geometry inputs are deliberately reused from the [representation tests](../complex-sv-core/README.md) to exercise the distinct preprocessing and interpretation operations.

The reference probe calls the original one-contig interpretation and final variant construction methods. It uses a local insertion-ordered grouping step in place of Spark scheduling. Rust uses in-memory groups in first-seen order and sorts evidence names by UTF-16 code units. Distributed partitioning, shuffle behavior, reference broadcasts, Spark launchers and file outputs remain open. No public tool entry was added. The probes and external Java reference are excluded from the production source.
