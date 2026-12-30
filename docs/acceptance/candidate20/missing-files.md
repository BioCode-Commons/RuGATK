# Candidate 20 missing Java-to-Rust file counterparts

The frozen C20 source has 1,504 exact-path Rust counterparts for 1,594 production GATK Java files, with **89 missing exact paths** and **one separately classified package metadata file**. The original is pinned to GATK 4.7.0.0 commit `0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8`. Tests under `src/test` and the single `testutils` file under `src/main/java` are excluded. All 2,720 C20 source hashes were verified before this inventory.

The mapping rule replaces `src/main/java` with `src/main/rust` and `.java` with `.rs`, retaining package paths and capitalization. A missing exact path is not proof that equivalent behavior is absent everywhere. Existing paths are not proof of complete functions, options, or semantic parity. This is a fresh file inventory; the method-level parser was not rerun. Vendored RuPicard and external RuHTSJDK are outside the original GATK file count.

The 17 missing registered visible CLI tools are a separate inventory. Some of those tools already have partial Rust source files; these counts must not be added or equated.

[Complete file map](file-map.tsv) | [Missing-file TSV](missing-files.tsv) | [Machine-readable summary](source-map-summary.json)

Four paths absent from C19 now exist in C20: `PSPathogenAlignmentHit.rs`, `PSPathogenTaxonScore.rs`, `PSScorer.rs`, and `PathSeqScoreSpark.rs`. Their existence does not certify all methods.

All directory headings below are relative to `src/main/java/org/broadinstitute/hellbender/`. Each listed Java file lacks the corresponding exact Rust path.

## Repository package root (1)

- `CommandLineArgumentValidatorMain.java`

## cmdline (2)

- `CommandLineArgumentValidator.java`
- `TestProgramGroup.java`

## engine/spark (2)

- `AddContextDataToReadSpark.java`
- `AddContextDataToReadSparkOptimized.java`

## tools (3)

- `AnalyzeSaturationMutagenesis.java`
- `HaplotypeCallerSpark.java`
- `StructuralVariantDiscoverer.java`

## tools/copynumber/segmentation (2)

- `AlleleFractionKernelSegmenter.java`
- `CopyRatioKernelSegmenter.java`

## tools/examples (18)

- `ExampleAssemblyRegionWalker.java`
- `ExampleAssemblyRegionWalkerSpark.java`
- `ExampleFeatureWalker.java`
- `ExampleIntervalWalker.java`
- `ExampleIntervalWalkerSpark.java`
- `ExampleLocusWalker.java`
- `ExampleLocusWalkerSpark.java`
- `ExamplePartialReadWalker.java`
- `ExamplePostTraversalPythonExecutor.java`
- `ExampleReadWalkerWithReference.java`
- `ExampleReadWalkerWithReferenceSpark.java`
- `ExampleReadWalkerWithVariants.java`
- `ExampleReadWalkerWithVariantsSpark.java`
- `ExampleReferenceWalker.java`
- `ExampleStreamingPythonExecutor.java`
- `ExampleTwoPassVariantWalker.java`
- `ExampleVariantWalker.java`
- `ExampleVariantWalkerSpark.java`

## tools/examples/metrics/multi (7)

- `ExampleCollectMultiMetricsSpark.java`
- `ExampleMultiMetrics.java`
- `ExampleMultiMetricsArgumentCollection.java`
- `ExampleMultiMetricsCollector.java`
- `ExampleMultiMetricsCollectorSpark.java`
- `PerUnitExampleMultiMetricsCollector.java`
- `PerUnitExampleMultiMetricsCollectorArgs.java`

## tools/examples/metrics/single (4)

- `ExampleCollectSingleMetricsSpark.java`
- `ExampleSingleMetrics.java`
- `ExampleSingleMetricsArgumentCollection.java`
- `ExampleSingleMetricsCollectorSpark.java`

## tools/spark/pathseq (15)

- `ContainsKmerReadFilter.java`
- `ContainsKmerReadFilterSpark.java`
- `HostAlignmentReadFilter.java`
- `PSBwaAligner.java`
- `PSBwaAlignerSpark.java`
- `PSBwaArgumentCollection.java`
- `PSBwaFilter.java`
- `PSBwaUtils.java`
- `PSFilter.java`
- `PSFilterArgumentCollection.java`
- `PSPairedUnpairedSplitterSpark.java`
- `PSScoreArgumentCollection.java`
- `PathSeqBwaSpark.java`
- `PathSeqFilterSpark.java`
- `PathSeqPipelineSpark.java`

## tools/spark/pathseq/loggers (7)

- `PSFilterEmptyLogger.java`
- `PSFilterFileLogger.java`
- `PSFilterLogger.java`
- `PSFilterMetrics.java`
- `PSScoreFileLogger.java`
- `PSScoreLogger.java`
- `PSScoreMetrics.java`

## tools/spark/pipelines (1)

- `ReadsPipelineSpark.java`

## tools/spark/sv/discovery (2)

- `BreakEndVariantType.java`
- `SvDiscoverFromLocalAssemblyContigAlignmentsSpark.java`

## tools/spark/sv/discovery/inference (10)

- `BreakpointComplications.java`
- `BreakpointsInference.java`
- `CpxVariantCanonicalRepresentation.java`
- `CpxVariantInducingAssemblyContig.java`
- `CpxVariantInterpreter.java`
- `CpxVariantReInterpreterSpark.java`
- `CpxVariantType.java`
- `NovelAdjacencyAndAltHaplotype.java`
- `SegmentedCpxVariantSimpleVariantExtractor.java`
- `SimpleNovelAdjacencyInterpreter.java`

## tools/spark/sv/evidence (1)

- `FermiLiteAssemblyHandler.java`

## tools/spark/sv/utils (1)

- `SingleSequenceReferenceAligner.java`

## tools/walkers/genotyper (1)

- `UnifiedArgumentCollection.java`

## tools/walkers/haplotypecaller (5)

- `AlleleFilteringHC.java`
- `KMerCounter.java`
- `NearbyKmerErrorCorrector.java`
- `PileupReadErrorCorrector.java`
- `ReadErrorCorrector.java`

## tools/walkers/haplotypecaller/graphs (2)

- `JTBestHaplotype.java`
- `JunctionTreeKBestHaplotypeFinder.java`

## tools/walkers/haplotypecaller/readthreading (1)

- `JunctionTreeLinkedDeBruijnGraph.java`

## tools/walkers/mutect/filtering (1)

- `FilterMutectCalls.java`

## utils/read (3)

- `ArtificialBAMBuilder.java`
- `ArtificialReadIterator.java`
- `ArtificialReadQueryIterator.java`

## Package metadata

`src/main/java/org/broadinstitute/hellbender/utils/tsv/package-info.java` is package metadata and is not counted among the 89 missing implementation paths.
