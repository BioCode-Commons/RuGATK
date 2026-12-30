# Complex structural variant representation

This increment adds CpxVariantType, CpxVariantInducingAssemblyContig and CpxVariantCanonicalRepresentation. It includes the supporting fine-tuned contig model, canonical reference segments, signed rearrangement descriptions, strand-aware sequence extraction, typed variant construction, and the corresponding Kryo payload readers and writers.

The comparison used [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8) as an isolated external reference. No Java runtime, JNI dependency or new third-party package was added. Rust callers of `SvType::getTypeSpecificAttributes` now receive a slice of pairs with owned String keys. Callers requiring static string keys may need adaptation. This supports annotation names supplied at runtime.

## Scope and evidence

All 50 library tests passed with all features enabled. Two native probes were built in release mode from the same frozen source. Each probe was compared with the original implementation on eight Sphere nodes. Every node had a distinct synthetic dataset, with differences in input bodies even after removal of case identifiers. Native process and file traces showed one native execution per batch and no Java runtime access.

| Component | Successful returns | Expected rejections | Output bytes per implementation |
| --- | ---: | ---: | ---: |
| Type and complete builder fields | 160 | 64 | 146,880 |
| Geometry and canonical representation | 240 | 64 | 938,345 |

All structured outputs and diagnostics matched byte for byte. The release and debug runs use the same inputs and count once. The [validation record](validation.json) includes production file hashes, fixture and output digests, trace digests, and the separate build identities. Only native production code and its inline unit tests are part of the source increment. The probes and external Java reference remain outside the production tree.

The type matrix covered dynamic annotations, overrides, signed length arithmetic, invalid coordinates and alleles, and raw floating-point values. The geometry matrix covered overlapping reference intervals, disjoint insertions, clipping, forward and reverse strands, repeated spans, single-base and adjacent boundaries, malformed inputs and the serialized payloads of both representations. Each successful geometry row round-tripped both objects and compared their encoded bytes. Direct component controls included padding and classifications that a discovery driver might route elsewhere.

Three previously missing exact source paths are present. The resulting inventory has 1,507 exact Rust paths, 86 missing paths and one package metadata file out of 1,594 production Java files. The rule and original baseline are documented in [C20](../candidate20/README.md). The file inventory does not certify method parity. The public command list is unchanged.

The scope excludes distributed discovery, interpreter preprocessing, final output files, inherited identity-sensitive equality, and JVM-specific object hash values. Those obligations remain open.
