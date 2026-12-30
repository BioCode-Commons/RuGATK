# C20 bounded acceptance and open gaps

This publication preserves the C20 production sources tested on Sphere w0 through w7. It includes the native RuPicard snapshot, native BWA integration, PathSeq k-mer/taxonomy/scoring implementations, FindBadGenomicKmersSpark, and accumulated local I/O corrections. **Full GATK acceptance remains incomplete.** No private C21, HaplotypeCaller, or FilterMutectCalls draft is included.

The original reference is GATK 4.7.0.0 at `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`, with Picard 3.5.0. The official Java distribution is an external differential-test oracle only; it is not a production dependency or part of this repository's native package.

## Frozen source and dependencies

| Identity | Value |
| --- | --- |
| Source base before this publication | `f5410fb899d6d904f5902c5d73baa449bedabf67` |
| Tested source archive SHA-256 | `d049271676207b11c41023003e7533224350ec861922e34b64accdd3d8905eb1` |
| Tested `gatk-rs` SHA-256 | `1a45da874e90fd4b62164bb11eed549784abcaad8bb91406798592926b7b98f5` |
| Vendored RuPicard | `8dccd9b704d9469a63f36fe22609107725d3767b` |
| RuHTSJDK | `d503df096ea1d17891faf7327d144603645556a0` |
| Official GATK JAR SHA-256 | `882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365` |

The tested snapshot has 2,720 files. Every production, build, dependency, resource, and example file in this publication remains byte-identical to it. Publication adds acceptance documentation and corrects README descriptions only. The [frozen manifest](frozen-source-manifest.json) records the pre-publication snapshot; its README hash intentionally describes the tested archive, before the documentation corrections. No tracked source file from the original base is deleted. All 710 vendored RuPicard Rust files match the recorded upstream revision. Later RuPicard fixes require a separate integrated candidate and fresh acceptance.

Build, release, generated-help, dependency metadata, frozen-source, and native-package checks passed. Integrated workspace library tests report 43 and 12 passing cases, plus one zero-test target. This is not a claim that all dependency tests ran. The package contains eight product executables, seven acceptance probes, and two native libraries; all 17 artifacts were checked before deployment and again on each node.

The [dependency audit](dependency-audit.json) resolves 210 packages. The [native package audit](native-package-audit.json) found no Java/JAR/class assets, JNI exports, or JVM-linked dependencies. Actual native test traces also found no Java launch. This is not a Rust-only dependency claim: native C/assembly components include BWA, compression libraries, and transitive ring. Some tools retain the Python/R runtime requirements described in the repository README.

## Fresh C20 data comparisons

| Matrix | Scope | Result |
| --- | --- | --- |
| PathSeq w0 regression | 85 cases | 54 nonempty matches, 4 header-only matches, 26 matched rejections, 1 separate alias audit |
| PathSeq eight-node main matrix | 368 cases, 46 per node | 192 nonempty matches, 24 header-only matches, 128 matched expected rejections; 16 shared original partition rejections and 8 alias audits retained separately |
| Positive paired-SAM supplement v2 | 16 cases, 2 per node | 16 strict nonempty matches, complete read conservation and physical partition checks |
| Focused shared I/O | 8 original branches plus separately recorded controls | Successful BAI, CRAM, VCF/BGZF/TBI and query controls; original invalid-fixture and samtools discovery failures preserved |

The eight-node datasets are distinct synthetic reads and taxonomies, with seeds 6100 through 6107 and different input hashes. They are not eight real microbial cohorts. Each node runs local Spark semantics; this does not validate a distributed eight-node Spark cluster.

The eight-node main matrix produced 6,361 records and 1,640 score rows per producer across 216 successful output pairs. Complete alignment fields, tags, headers, record order, shard membership, and score files matched. All 216 score files were byte-identical; 3,280 finite binary64 cells had a maximum distance of 0 ULP. All 368 native CLI calls have Java-free traces, and input hashes remained unchanged.

The separately frozen positive supplement used the same paired-SAM bytes and query names with a 428-byte split rule derived before invocation. It exercised 4 to 8 physical partitions per node. All 16 actual CLI pairs conserved 316 records and matched 112 score rows per producer; all score bytes matched and all 224 finite numeric cells were 0 ULP apart. Original-only event-log diagnostics and a byte-exact native partition-module probe independently checked the physical partition evidence. They are separate diagnostics, not extra public-tool passes. All 16 native CLI traces and eight iterator-probe traces were Java-free.

The general numeric acceptance rule permits a difference of at most 1 ULP while retaining raw values and special-value checks. These PathSeq matrices required no tolerance waiver. Declared provenance normalization covers input/output paths and the metrics start-time line; it does not remove alignment or score fields.

The original 180-byte paired-SAM cases remain 16 shared original rejections, and all eight wide-group alias controls remain separate audits. A prior 214-byte supplement also failed and remains preserved. Native `spark.eventLog.enabled` is unsupported (exit 69); v2 product commands omit this property, with original-only instrumentation isolated in diagnostic replays. Successful larger-split controls do not erase these limitations. Accepting `--use-nio true` for SAM does not establish a separate NIO SAM reader: the pinned original still uses Hadoop text splitting.

Focused shared I/O controls retain an original invalid strict-index fixture and a samtools CRAM+BAI discovery failure. A separately derived valid fixture produced an exact BAI and correct interval queries. Both original and native CRAM writers produced the same 1,823-byte CRAM and 176-byte BAI. Explicit original/native queries validated that generated index; an additional eight-case control validated an existing CRAI. No CRAI was substituted for the generated BAI. Real-cohort read/variant payloads remain on Sphere; exported evidence contains metadata and hashes.

## Entry and source coverage

The actual full-feature binary lists **295 of 312 fixed visible tools**, with no hidden examples registered. The remaining 17 entries are:

- AnalyzeSaturationMutagenesis
- CpxVariantReInterpreterSpark
- DiscoverVariantsFromContigAlignmentsSAMSpark
- FilterMutectCalls
- FindBreakpointEvidenceSpark
- HaplotypeCaller
- HaplotypeCallerSpark
- LocalAssembler
- Mutect2
- PathSeqBwaSpark
- PathSeqFilterSpark
- PathSeqPipelineSpark
- RampedHaplotypeCaller
- ReadsPipelineSpark
- StructuralVariantDiscoverer
- StructuralVariationDiscoveryPipelineSpark
- SvDiscoverFromLocalAssemblyContigAlignmentsSpark

An existing entry is not full tool or option acceptance. The historical baseline's 155 tools with passing limited cases on all eight nodes are not automatically recertified on C20. Additional provider, algorithm, and option gaps remain, including nonlocal Spark execution and native event logging. Newer private caller implementations remain separate from this publication.

A fresh file inventory finds **1,504 exact-path Rust counterparts, 89 missing paths, and one package-metadata file** among 1,594 non-test Java files. Four PathSeq paths are newly present relative to the C19 inventory. See the [complete missing-file list](missing-files.md), [all-file table](file-map.tsv), and [inventory summary](source-map-summary.json). This exact-path check is not method-level or semantic equivalence; no method-mapping rerun is claimed here. The 89 files and 17 missing CLI entries are different scopes.

## Evidence retained

The checked-in [evidence index](evidence-index.json) records SHA-256 identities for the complete local reports, immutable raw-result aggregations, and leaf audits. Original argv, diagnostics, result rows, input hashes, traces, and products remain in their versioned acceptance archives and on Sphere. Shared-original failures, alias audits, and unsuccessful pilot observations remain unchanged. A recovered SSH connection on w3/w4 did not restart their product batches.

No claim in this report transfers results from another executable hash or treats help output, empty results, or matching failures as nonempty functional acceptance.
