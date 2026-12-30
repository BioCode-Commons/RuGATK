# HaplotypeCaller assembly and source coverage

## Scope

The reference was [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8). The external comparison ran on w0. Sphere workers w0 through w7 each ran the Linux x86-64 all-features Rust binary against a different coordinate-sorted human BAM slice. Each input had a distinct SHA-256 and a different chromosome 20 interval. The eight slices come from one sample and do not test multi-sample behavior.

| Worker | Interval |
| --- | --- |
| w0 | 20:9999910-10000410 |
| w1 | 20:10007247-10007747 |
| w2 | 20:10014121-10014621 |
| w3 | 20:10021747-10022247 |
| w4 | 20:10027501-10028001 |
| w5 | 20:10033862-10034362 |
| w6 | 20:13000855-13001355 |
| w7 | 20:13007801-13008301 |

## Results

All 232 executions met their case expectations. The option suite included 152 successful outputs and 48 expected rejections. The regression suite added 24 successful outputs and eight expected rejections. Both suites used the same eight default controls. After excluding those repeats, [the case table](cases.tsv) records **168 positive checks and 56 expected rejections**. Each table row covers eight workers. The counted column excludes the duplicate controls from the total.

Each run used the sample BAM and interval above with `--force-active true --native-pair-hmm-threads 1 -ERC GVCF --create-output-variant-index false`. The option suite also ran the native executable with an empty environment except for a nonexistent PATH. The original GATK JAR was isolated from the native release. Raw commands, input digests, logs and outputs remain on Sphere under `checks/hc-options-01`.

Positive checks required success and a nonempty gVCF. Every byte, including the sample column and header definitions, matched after excluding only the tool-specific GATKCommandLine line. BCFtools 1.22 converted both files to BCF, built indexes and queried each interval. The sample, alleles, GT, GQ, DP and PL values matched. No floating-point tolerance was needed. The default, higher minimum pruning and adaptive pruning settings produced 12, 1 and 22 variant records across the eight intervals, respectively.

Negative checks required the expected nonzero status, the matching diagnostic and no output variant file. A regression test also checks preservation of a pre-existing output when assembly options conflict. Full-feature library tests passed 139 cases and the default library passed 113. The suites overlap.

## Limitations

This covers specific local HaplotypeCaller paths. It leaves assembly diagnostics and graph output, other calling modes, large datasets, Spark execution, and full error and argument parity open. Six upstream assembly options still lack CLI bindings in this build. They are `--debug-assembly`, `--debug-graph-transformations`, `--debug-assembly-variants-out`, `--graph-output`, `--haplotype-debug-histogram-output` and `--capture-assembly-failure-bam`.

The [remaining file list](unmapped.tsv) uses paths relative to src/main/java. Of 1,595 upstream files, we excluded TestingReadThreadingGraph.java under testutils and package-info.java. Of the remaining 1,593, 1,531 have exact-path Rust counterparts and 62 lack one. The gaps include 29 example sources and three empty Java files. Method, overload and behavioral coverage require separate review.

## SHA-256 identities

| Artifact | SHA-256 |
| --- | --- |
| Official GATK JAR | 882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365 |
| Tested gatk-rs | b9833c52346a1f716652ee225800e38ceed9e8eb9448b45803f2ef6d186b017e |
| Option comparison JSON | a8997a34bbf53071fce9dff16411283f4745ff2473f0d672b919cd6c262f4867 |
| Regression comparison JSON | 4a11d5babbe66473139fed10b819837056c33fe7699dfdea9d87d3c832ff1827 |
