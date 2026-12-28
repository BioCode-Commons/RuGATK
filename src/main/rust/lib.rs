//! Native implementations mapped to the matching GATK source package paths.
#[cfg(all(feature="rust-import",any(feature="genotype-jni",feature="htsjdk-jni",feature="jdk-math")))]
compile_error!("Build rust-import in isolation using --no-default-features");
#[cfg(all(feature = "jvm-free", any(feature = "genotype-jni", feature = "htsjdk-jni", feature = "jdk-math")))]
compile_error!("Use --no-default-features --features jvm-free without JNI features");
#[path = "org/broadinstitute/hellbender/tools/walkers/bqsr/BaseRecalibrator.rs"]
pub mod base_recalibrator;
#[path = "org/broadinstitute/hellbender/transformers/BQSRReadTransformer.rs"]
pub mod bqsr_read_transformer;
#[path = "org/broadinstitute/hellbender/utils/recalibration/BaseRecalibrationEngine.rs"]
pub mod base_recalibration_engine;
#[path = "org/broadinstitute/hellbender/utils/recalibration/ReadRecalibrationInfo.rs"]
pub mod read_recalibration_info;
#[path = "org/broadinstitute/hellbender/utils/recalibration/RecalDatum.rs"]
pub mod recal_datum;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/QualityUtils/BQSR.rs"]
pub(crate) mod quality_utils_bqsr;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/baq/BAQ.rs"]
pub(crate) mod baq;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/bqsr/ApplyBQSR.rs"]
pub(crate) mod apply_bqsr;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/bqsr/AnalyzeCovariates.rs"]
pub(crate) mod analyze_covariates;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/ComposeSTRTableFile.rs"]
pub(crate) mod compose_str_table_file;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/BufferedReferenceBases.rs"]
pub(crate) mod buffered_reference_bases;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrLocus.rs"]
pub(crate) mod dragstr_locus;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/BinaryTableReader.rs"]
pub(crate) mod binary_table_reader;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/BinaryTableWriter.rs"]
pub(crate) mod binary_table_writer;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrLocusUtils.rs"]
pub(crate) mod dragstr_locus_utils;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/STRDecimationTable.rs"]
pub(crate) mod str_decimation_table;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/dragstr/STRTableFileBuilder.rs"]
pub(crate) mod str_table_file_builder;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/dragstr/STRTableFile.rs"]
pub(crate) mod str_table_file;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/CalibrateDragstrModel.rs"]
pub(crate) mod calibrate_dragstr_model;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/varianteval/VariantEval.rs"]
pub(crate) mod variant_eval;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/metrics/analysis/AlleleFrequencyQCMetric.rs"]
pub(crate) mod allele_frequency_qc_metric;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/CalculateGenotypePosteriors.rs"]
pub(crate) mod calculate_genotype_posteriors;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/samples/MendelianViolation.rs"]
pub(crate) mod mendelian_violation;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/SelectVariants/native.rs"]
pub(crate) mod select_variants_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/PedigreeAnnotation/native.rs"]
pub(crate) mod pedigree_annotation_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/PossibleDeNovo.rs"]
pub(crate) mod possible_de_novo;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/TransmittedSingleton.rs"]
pub(crate) mod transmitted_singleton;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/VariantAnnotator.rs"]
pub(crate) mod variant_annotator;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
pub use variant_annotator::allele_pseudo_depth;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/MultiVariantInputArgumentCollection.rs"]
pub(crate) mod multi_variant_input_argument_collection;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantWalker/native.rs"]
pub(crate) mod multi_variant_walker_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVStratify.rs"]
pub(crate) mod sv_stratify;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVAnnotate.rs"]
pub(crate) mod sv_annotate;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVConcordance.rs"]
pub(crate) mod sv_concordance;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVCluster.rs"]
pub(crate) mod sv_cluster;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/GroupedSVCluster.rs"]
pub(crate) mod grouped_sv_cluster;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/SVClusterEngineFactory.rs"]
pub(crate) mod sv_cluster_engine_factory;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/CanonicalSVCollapser.rs"]
pub(crate) mod canonical_sv_collapser;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/CNVLinkage.rs"]
pub(crate) mod cnv_linkage;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/SVClusterEngine.rs"]
pub(crate) mod sv_cluster_engine;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/JointGermlineCNVSegmentation.rs"]
pub(crate) mod joint_germline_cnv_segmentation;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/funcotator/FilterFuncotations.rs"]
pub(crate) mod filter_funcotations;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/funcotator/FuncotateSegments.rs"]
pub(crate) mod funcotate_segments;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/funcotator/FuncotatorDataSourceDownloader.rs"]
pub(crate) mod funcotator_data_source_downloader;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/BinnedCNVLinkage.rs"]
pub(crate) mod binned_cnv_linkage;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKSVVariantContextUtils.rs"]
pub(crate) mod gatksv_variant_context_utils;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/SVClusterWalker.rs"]
pub(crate) mod sv_cluster_walker;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/PloidyTable.rs"]
pub(crate) mod ploidy_table;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/SVAlleleCounter.rs"]
pub(crate) mod sv_allele_counter;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/stratify/OptionalSVStratificationEngineArgumentsCollection.rs"]
pub(crate) mod optional_sv_stratification_arguments;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/ClusteringParameters.rs"]
pub(crate) mod sv_clustering_parameters;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/SVClusterEngineArgumentsCollection.rs"]
pub(crate) mod sv_cluster_arguments;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/SVClusterLinkage.rs"]
pub(crate) mod sv_cluster_linkage;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/CanonicalSVLinkage.rs"]
pub(crate) mod canonical_sv_linkage;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/cluster/StratifiedClusteringTableParser.rs"]
pub(crate) mod stratified_clustering_table_parser;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/concordance/ClosestSVFinder.rs"]
pub(crate) mod closest_sv_finder;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/concordance/SVConcordanceAnnotator.rs"]
pub(crate) mod sv_concordance_annotator;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/concordance/SVConcordanceLinkage.rs"]
pub(crate) mod sv_concordance_linkage;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/concordance/StratifiedConcordanceEngine.rs"]
pub(crate) mod stratified_concordance_engine;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVAnnotateEngine.rs"]
pub(crate) mod sv_annotate_engine;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/SVSegment.rs"]
pub(crate) mod sv_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVUtils.rs"]
pub(crate) mod sv_annotation_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVKmer.rs"]
pub mod sv_kmer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVKmerLong.rs"]
pub mod sv_kmer_long;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVKmerShort.rs"]
pub mod sv_kmer_short;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVKmerizer.rs"]
pub mod sv_kmerizer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVDUSTFilteredKmerizer.rs"]
pub mod sv_dust_filtered_kmerizer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/KmerAndCount.rs"]
pub mod kmer_and_count;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/KmerAndInterval.rs"]
pub mod kmer_and_interval;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/CNVInputReader.rs"]
pub mod cnv_input_reader;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVVCFReader.rs"]
pub mod sv_vcf_reader;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SvDiscoveryUtils.rs"]
pub mod sv_discovery_utils;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SvDiscoveryInputMetaData.rs"]
pub mod sv_discovery_input_metadata;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/StructuralVariationDiscoveryPipelineSpark.rs"]
pub mod structural_variation_discovery_pipeline_spark;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/DiscoverVariantsFromContigAlignmentsSAMSpark.rs"]
pub mod discover_variants_from_contig_alignments_sam_spark;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVContext.rs"]
pub mod sv_context;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/GATKSVVCFHeaderLines.rs"]
pub mod gatksv_vcf_header_lines;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVVCFWriter.rs"]
pub mod sv_vcf_writer;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/StructuralVariantDiscoverer.rs"]
pub mod structural_variant_discoverer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SvType.rs"]
pub mod sv_type;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SimpleSVType.rs"]
pub mod simple_sv_type;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/AnnotatedVariantProducer.rs"]
pub mod annotated_variant_producer;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/StructuralVariantFilter.rs"]
pub mod structural_variant_filter;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SVMappingQualityFilter.rs"]
pub mod sv_mapping_quality_filter;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SVAlignmentLengthFilter.rs"]
pub mod sv_alignment_length_filter;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/ImpreciseVariantDetector.rs"]
pub mod imprecise_variant_detector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/GATKSVVCFConstants.rs"]
pub(crate) mod gatksv_vcf_constants;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/SVCallRecord.rs"]
pub(crate) mod sv_call_record;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/SplitReadSite.rs"]
pub mod split_read_site;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/SVCallRecordUtils.rs"]
pub(crate) mod sv_call_record_utils;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/stratify/SVStratificationEngine.rs"]
pub(crate) mod sv_stratification_engine;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/stratify/SVStratificationEngineArgumentsCollection.rs"]
pub(crate) mod sv_stratification_arguments;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/sv/stratify/RequiredSVStratificationEngineArgumentsCollection.rs"]
pub(crate) mod required_sv_stratification_arguments;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/CombineGVCFs.rs"]
pub(crate) mod combine_gvcfs;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/gnarlyGenotyper/GnarlyGenotyper.rs"]
pub(crate) mod gnarly_genotyper;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/gnarlyGenotyper/GnarlyGenotyperEngine.rs"]
pub(crate) mod gnarly_genotyper_engine;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantDataSource/native.rs"]
pub(crate) mod multi_variant_data_source_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/PosteriorProbabilitiesUtils/native.rs"]
pub(crate) mod posterior_probabilities_utils_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/samples/SampleDB.rs"]
pub(crate) mod sample_db;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/FamilyLikelihoods.rs"]
pub(crate) mod family_likelihoods;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantWalkerGroupedOnStart.rs"]
pub(crate) mod multi_variant_walker_grouped_on_start;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/InterleavingListSpliterator.rs"]
pub(crate) mod interleaving_list_spliterator;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrHyperParameters.rs"]
pub(crate) mod dragstr_hyper_parameters;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DoubleSequence.rs"]
pub(crate) mod double_sequence;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DragstrParamsBuilder.rs"]
pub(crate) mod dragstr_params_builder;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrParametersEstimator.rs"]
pub(crate) mod dragstr_parameters_estimator;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrLocusCase.rs"]
pub(crate) mod dragstr_locus_case;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/DragstrLocusCases.rs"]
pub(crate) mod dragstr_locus_cases;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/dragstr/StratifiedDragstrLocusCases.rs"]
pub(crate) mod stratified_dragstr_locus_cases;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DragstrParamUtils/native.rs"]
pub mod dragstr_param_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/transformers/DRAGENMappingQualityReadTransformer/native.rs"]
pub(crate) mod dragen_mapping_quality_native;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/ZipUtils.rs"]
pub(crate) mod zip_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/bqsr/GatherBQSRReports.rs"]
pub(crate) mod gather_bqsr_reports;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/ApplyBQSRSpark.rs"]
pub(crate) mod apply_bqsr_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/BaseRecalibratorSpark.rs"]
pub(crate) mod base_recalibrator_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/BQSRPipelineSpark.rs"]
pub(crate) mod bqsr_pipeline_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/transforms/BaseRecalibratorSparkFn.rs"]
pub(crate) mod base_recalibrator_spark_fn;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/spark/JoinReadsWithVariants.rs"]
pub(crate) mod join_reads_with_variants;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/AutoCloseableCollection.rs"]
pub(crate) mod auto_closeable_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/FeatureContext/native.rs"]
pub(crate) mod feature_context_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/transforms/ApplyBQSRSparkFn.rs"]
pub(crate) mod apply_bqsr_spark_fn;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/ApplyBQSRArgumentCollection.rs"]
pub(crate) mod apply_bqsr_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/ApplyBQSRUniqueArgumentCollection.rs"]
pub(crate) mod apply_bqsr_unique_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReport.rs"]
pub(crate) mod gatk_report;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReportTable.rs"]
pub(crate) mod gatk_report_table;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReportColumn.rs"]
pub(crate) mod gatk_report_column;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReportDataType.rs"]
pub(crate) mod gatk_report_data_type;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReportColumnFormat.rs"]
pub(crate) mod gatk_report_column_format;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/report/GATKReportVersion.rs"]
pub(crate) mod gatk_report_version;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/text/TextFormattingUtils.rs"]
pub(crate) mod text_formatting_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/recalibration/RecalibrationReport.rs"]
pub(crate) mod recalibration_report;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/recalibration/RecalibrationArgumentCollection.rs"]
pub(crate) mod recalibration_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/recalibration/QuantizationInfo.rs"]
pub(crate) mod quantization_info;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/recalibration/QualQuantizer.rs"]
pub(crate) mod qual_quantizer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/NestedIntegerArray.rs"]
pub(crate) mod nested_integer_array;
#[path = "org/broadinstitute/hellbender/utils/recalibration/RecalibrationTables.rs"]
pub mod recalibration_tables;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.rs"]
pub mod allele_subsetting_utils;
#[path = "org/broadinstitute/hellbender/utils/BaseUtils.rs"]
pub mod base_utils;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/ContextCovariate.rs"]
pub mod context_covariate;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/Covariate.rs"]
pub mod covariate;
#[path = "org/broadinstitute/hellbender/utils/recalibration/EventType.rs"]
pub mod event_type;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/CycleCovariate.rs"]
pub mod cycle_covariate;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/QualityScoreCovariate.rs"]
pub mod quality_score_covariate;
#[path = "org/broadinstitute/hellbender/utils/recalibration/RecalUtils.rs"]
pub mod recal_utils;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/StandardCovariateList.rs"]
pub mod standard_covariate_list;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/CovariateKeyCache.rs"]
pub mod covariate_key_cache;
#[path = "org/broadinstitute/hellbender/utils/LRUCache.rs"]
pub mod lru_cache;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/PerReadCovariateMatrix.rs"]
pub mod per_read_covariate_matrix;
#[path = "org/broadinstitute/hellbender/utils/recalibration/covariates/ReadGroupCovariate.rs"]
pub mod read_group_covariate;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/CountBases.rs"]
pub mod count_bases;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/CountBasesInReference.rs"]
pub mod count_bases_in_reference;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/CountReads.rs"]
pub mod count_reads;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/CountReads/native.rs"]
pub mod count_reads_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/FlagStat/native.rs"]
pub mod flag_stat_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/GetSampleName/native.rs"]
pub mod get_sample_name_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/GATKTool/read_headers.rs"]
pub mod read_headers_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/PrintReadsHeader/native.rs"]
pub mod print_reads_header_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/CountBases/native.rs"]
pub mod count_bases_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReadWalker/native.rs"]
pub mod read_walker_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/MarkedOpticalDuplicateReadFilter.rs"]
pub mod marked_optical_duplicate_read_filter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/PSPairedUnpairedSplitterSpark.rs"]
pub mod ps_paired_unpaired_splitter_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/PSTreeNode.rs"]
pub mod ps_tree_node;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/PSTree.rs"]
pub mod ps_tree;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/PSUtils.rs"]
pub mod ps_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSFilterLogger.rs"]
pub mod ps_filter_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSFilterEmptyLogger.rs"]
pub mod ps_filter_empty_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSFilterFileLogger.rs"]
pub mod ps_filter_file_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSFilterMetrics.rs"]
pub mod ps_filter_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSScoreLogger.rs"]
pub mod ps_score_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSScoreFileLogger.rs"]
pub mod ps_score_file_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pathseq/loggers/PSScoreMetrics.rs"]
pub mod ps_score_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/validation/CompareBaseQualities.rs"]
pub mod compare_base_qualities;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/PicardCommandLineProgram.rs"]
pub(crate) mod picard_command_line_program;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/qc/TransferReadTags.rs"]
pub mod transfer_read_tags;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadQueryNameComparator.rs"]
pub mod read_query_name_comparator;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/GATKTool/queryname.rs"]
pub mod queryname_sam;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/GATKReadWriter.rs"]
pub(crate) mod gatk_read_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/SAMFileGATKReadWriter/native.rs"]
pub(crate) mod sam_file_gatk_read_writer_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/qc/PostProcessReadsForRSEM.rs"]
pub mod post_process_reads_for_rsem;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/qc/ReadPair.rs"]
pub mod read_pair;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/validation/CompareMatrix.rs"]
pub mod compare_matrix;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/GATKDataSource.rs"]
pub mod gatk_data_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReadsDataSource.rs"]
pub mod reads_data_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReadsPathDataSource/indexed.rs"]
pub mod indexed_bam_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReadsContext.rs"]
pub mod reads_context;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/IntervalPileup.rs"]
pub mod interval_pileup;
#[path = "org/broadinstitute/hellbender/tools/walkers/CountVariants.rs"]
pub mod count_variants;
#[cfg(all(feature = "native-genotypes",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/IntervalArgumentCollection/native.rs"]
mod interval_argument_collection_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredIntervalArgumentCollection.rs"]
pub mod required_interval_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/nio/PathLineIterator.rs"]
pub mod path_line_iterator;
#[cfg(all(feature = "native-genotypes",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/GenomeLocSortedSet/native.rs"]
mod genome_loc_sorted_set_native;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AbstractConcordanceWalker.rs"]
mod abstract_concordance_walker;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/ConcordanceState.rs"]
pub mod concordance_state;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/ConcordanceSummaryRecord.rs"]
pub mod concordance_summary_record;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/FilterAnalysisRecord.rs"]
pub mod filter_analysis_record;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/Concordance.rs"]
pub mod concordance;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/MergeMutect2CallsWithMC3.rs"]
pub mod merge_mutect2_calls_with_mc3;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/CalculateMixingFractions.rs"]
pub mod calculate_mixing_fractions;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/MixingFraction/native.rs"]
pub mod mixing_fraction_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/AnnotateVcfWithBamDepth.rs"]
pub mod annotate_vcf_with_bam_depth;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/ReferenceBlockConcordance.rs"]
pub mod reference_block_concordance;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/EvaluateInfoFieldConcordance.rs"]
pub mod evaluate_info_field_concordance;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/InfoConcordanceRecord.rs"]
pub mod info_concordance_record;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaAlternateReferenceMaker.rs"]
pub mod fasta_alternate_reference_maker;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaReferenceMaker.rs"]
pub mod fasta_reference_maker;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/FlagStat.rs"]
pub mod flag_stat;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAlleleCounts.rs"]
pub mod genotype_allele_counts;
#[path = "org/broadinstitute/hellbender/utils/functional/IntBiConsumer.rs"]
pub mod int_bi_consumer;
#[path = "org/broadinstitute/hellbender/utils/functional/IntToDoubleBiFunction.rs"]
pub mod int_to_double_bi_function;
#[path = "org/broadinstitute/hellbender/utils/IndexRange.rs"]
pub mod index_range;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/IntegrationUtils.rs"]
pub mod integration_utils;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeIndexCalculator.rs"]
pub mod genotype_index_calculator;
#[cfg(any(feature = "jdk-math", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeLikelihoodCalculator.rs"]
pub mod genotype_likelihood_calculator;
#[path = "bridge/genotype_math.rs"]
mod genotype_math;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypesCache.rs"]
pub mod genotypes_cache;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/GetSampleName.rs"]
pub mod get_sample_name;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ContaminationFilter.rs"]
pub mod contamination_filter;
#[path = "bridge/htsjdk_io.rs"]
mod htsjdk_io;
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/GetPileupSummaries.rs"]
pub mod get_pileup_summaries;
#[path = "org/broadinstitute/hellbender/utils/Dirichlet.rs"]
pub mod dirichlet;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/FRDBQDUtils.rs"]
pub mod frdbqd_utils;
#[path = "org/broadinstitute/hellbender/utils/IntervalUtils.rs"]
pub mod interval_utils;
#[path = "org/broadinstitute/hellbender/utils/io/IOUtils.rs"]
mod io_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/io/Resource.rs"]
mod resource;
#[cfg(any(feature = "jvm-free", feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/utils/genotyper/LikelihoodMatrix.rs"]
pub mod likelihood_matrix;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/PicardCommandLineProgramExecutor.rs"]
pub mod picard_command_line_program_executor;
#[path = "org/broadinstitute/hellbender/exceptions/PicardNonZeroExitException.rs"]
pub mod picard_non_zero_exit_exception;
#[path = "org/broadinstitute/hellbender/Main.rs"]
pub mod main_program;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/DeprecatedToolsRegistry.rs"]
pub mod deprecated_tools_registry;
#[cfg(feature = "jdk-math")]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/Log10PairHMM.rs"]
pub mod pairhmm;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PairHMM.rs"]
pub mod pairhmm_factory;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/LikelihoodEngineArgumentCollection.rs"]
pub mod likelihood_engine_argument_collection;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PDPairHMM.rs"]
pub mod pd_pairhmm;
#[cfg(any(all(feature = "jdk-math", feature = "htsjdk-jni"), all(feature = "jvm-free", not(feature = "htsjdk-jni"))))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PDPairHMMNativeArgumentCollection.rs"]
pub mod pd_pairhmm_native_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PairHMMInputScoreImputation.rs"]
pub mod pairhmm_input_score_imputation;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PairHMMInputScoreImputator.rs"]
pub mod pairhmm_input_score_imputator;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReadLikelihoodCalculationEngine.rs"]
pub mod read_likelihood_calculation_engine;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PairHMMLikelihoodCalculationEngine.rs"]
pub mod pairhmm_likelihood_calculation_engine;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PairHMMNativeArgumentCollection.rs"]
pub mod pairhmm_native_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/StandardPairHMMInputScoreImputator.rs"]
pub mod standard_pairhmm_input_score_imputator;
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/NonSymmetricalPairHMMInputScoreImputator.rs"]
pub mod non_symmetrical_pairhmm_input_score_imputator;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReadWalker.rs"]
mod read_walker;
#[path = "org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.rs"]
pub mod reference_confidence_variant_context_merger;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger/native.rs"]
pub mod reference_confidence_variant_context_merger_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceWalker.rs"]
mod reference_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceWalker/native.rs"]
mod reference_walker_native;
#[path = "org/broadinstitute/hellbender/utils/HasGenomeLocation.rs"]
pub mod has_genome_location;
#[path = "org/broadinstitute/hellbender/utils/SimpleInterval.rs"]
pub mod simple_interval;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/reference/AbsoluteCoordinates.rs"]
pub mod absolute_coordinates;
#[path = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner.rs"]
pub mod smith_waterman;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanAligner.rs"]
pub mod smith_waterman_aligner;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/MannWhitneyU.rs"]
pub mod mann_whitney_u;
#[path = "org/broadinstitute/hellbender/engine/VariantWalker.rs"]
mod variant_walker;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/VariantLocusWalker.rs"]
pub mod variant_locus_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/VariantLocusWalker/native.rs"]
pub mod variant_locus_walker_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/FeatureDataSource/native.rs"]
mod feature_data_source_native;
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable.rs"]
pub mod variants_to_table;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/WellformedReadFilter.rs"]
mod wellformed_read_filter;

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/utils/GenomeLoc.rs"]
mod genome_loc;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/MRUCachingSAMSequenceDictionary.rs"]
pub mod mru_caching_sam_sequence_dictionary;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/GenomeLocParser.rs"]
mod genome_loc_parser;

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/utils/GenomeLocSortedSet.rs"]
mod genome_loc_sorted_set;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/IntervalSetRule.rs"]
mod interval_set_rule;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/IntervalMergingRule.rs"]
mod interval_merging_rule;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/IntervalArgumentCollection.rs"]
mod interval_argument_collection;
#[cfg(feature="htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalIntervalArgumentCollection.rs"]
mod optional_interval_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/ReferenceInputArgumentCollection.rs"]
pub mod reference_input_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/ReadInputArgumentCollection.rs"]
pub mod read_input_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredReadInputArgumentCollection.rs"]
pub mod required_read_input_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/ReadInputArgumentCollection/native.rs"]
pub mod read_input_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use read_input_argument_collection_native as read_input_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalReadInputArgumentCollection/native.rs"]
pub mod optional_read_input_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use optional_read_input_argument_collection_native as optional_read_input_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/ReferenceInputArgumentCollection/native.rs"]
pub mod reference_input_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use reference_input_argument_collection_native as reference_input_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalReferenceInputArgumentCollection/native.rs"]
pub mod optional_reference_input_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use optional_reference_input_argument_collection_native as optional_reference_input_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredReadInputArgumentCollection/native.rs"]
pub mod required_read_input_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use required_read_input_argument_collection_native as required_read_input_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredReferenceInputArgumentCollection.rs"]
pub mod required_reference_input_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/ShiftFasta.rs"]
pub mod shift_fasta;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalReferenceInputArgumentCollection.rs"]
pub mod optional_reference_input_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/GATKPath.rs"]
mod gatk_path;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/GATKPath/native.rs"]
pub mod gatk_path_native;

#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/SequenceDictionaryValidationArgumentCollection.rs"]
pub mod sequence_dictionary_validation_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalTextOutputArgumentCollection.rs"]
mod optional_text_output;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/fasta/CachingIndexedFastaSequenceFile.rs"]
pub mod cached_reference;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/fasta/CachingIndexedFastaSequenceFile/native.rs"]
pub mod cached_reference_native;

#[cfg(any(feature = "native-genotypes", feature = "native-genomicsdb"))]
#[path = "bridge/failure.rs"]
pub mod failure;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/gvs/bigquery/BigQueryUtils.rs"]
pub mod big_query_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/reference_types.rs"]
mod reference_types;

#[cfg(any(feature = "htsjdk-jni", feature = "native-import-cli"))]
#[path = "org/broadinstitute/hellbender/engine/FeatureInput.rs"]
pub mod feature_input;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureDataSource.rs"]
mod feature_data_source;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureIntervalIterator.rs"]
mod feature_interval_iterator;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/FeatureIntervalIterator/native.rs"]
mod feature_interval_iterator_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/IndexUtils.rs"]
mod index_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/ReadRuntime.rs"]
mod read_runtime;
#[cfg(feature = "htsjdk-jni")]
#[allow(dead_code)]
#[path = "bridge/reference_jvm.rs"]
mod reference_jvm;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/SAMRecordToGATKReadAdapter.rs"]
mod sam_record_read;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/SAMRecordToReadIterator.rs"]
mod sam_record_to_read_iterator;

// Library callers already supply UTF-8 tokens. Borrow them through parsing,
// and return the underlying diagnostic before the CLI renders an exit code.
#[cfg(feature = "jvm-free")]
fn run_read_program(
    tool: &str,
    args: &[String],
    execute: fn(&str, &[String]) -> failure::HtsResult<()>,
) -> Result<(), String> {
    let argv: Vec<_> = std::iter::once(tool).chain(args.iter().map(String::as_str)).collect();
    main_program::globalRequest(&argv)
        .unwrap_or_else(|| execute(tool, args))
        .map_err(|error| error.1)
}

#[cfg(not(feature = "htsjdk-jni"))]
macro_rules! read_entry {
    ($module:ident, $tool:literal, $execute:expr) => {
        pub mod $module {
            pub fn run(args: &[String]) -> Result<(), String> {
                #[cfg(feature = "jvm-free")]
                {
                    crate::run_read_program($tool, args, $execute)
                }
                #[cfg(not(feature = "jvm-free"))]
                {
                    crate::htsjdk_io::external_read_tool($tool, args)
                }
            }
        }
    };
}
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(count_bases, "CountBases", crate::read_walker_native::execute);
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(count_reads, "CountReads", crate::read_walker_native::execute);
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(flag_stat, "FlagStat", crate::read_walker_native::execute);
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(get_sample_name, "GetSampleName", |_, args| crate::get_sample_name_native::execute(args));

/// Process exit codes for the read commands, including GATK user and runtime errors.
pub fn run_read_cli(tool: &str, args: &[String]) -> std::process::ExitCode {
    #[cfg(feature = "jvm-free")]
    {
        let Some(run) = main_program::readCommand(tool) else {
            eprintln!("A USER ERROR has occurred: Unknown read tool {tool}");
            return std::process::ExitCode::FAILURE;
        };
        // Keep Main's global version/configuration checks before tool parsing.
        // Each library argument is one complete token, including empty values.
        let argv: Vec<_> = std::iter::once(tool)
            .chain(args.iter().map(String::as_str))
            .map(std::ffi::OsString::from)
            .collect();
        if let Some(status) = main_program::handleGlobalRequest(&argv) {
            return status;
        }
        run(tool, &argv[1..])
    }
    #[cfg(feature = "htsjdk-jni")]
    {
        use gatk_tool::cli::ReadTool;
        let kind = match tool {
            "CountReads" => ReadTool::CountReads,
            "CountBases" => ReadTool::CountBases,
            "FlagStat" => ReadTool::FlagStat,
            "PrintReads" => ReadTool::Reads,
            "AddOriginalAlignmentTags" => ReadTool::AddOriginalAlignmentTags,
            "SplitReads" => ReadTool::SplitReads,
            "UnmarkDuplicates" => ReadTool::UnmarkDuplicates,
            "RevertBaseQualityScores" => ReadTool::RevertBaseQualityScores,
            "FixMisencodedBaseQualityReads" => ReadTool::FixMisencodedBaseQualityReads,
            "GetSampleName" => ReadTool::SampleName,
            _ => {
                eprintln!("A USER ERROR has occurred: Unknown read tool {tool}");
                return std::process::ExitCode::FAILURE;
            }
        };
        gatk_tool::cli::run_with_args(kind, args)
    }
    #[cfg(not(any(feature = "htsjdk-jni", feature = "jvm-free")))]
    {
        match htsjdk_io::external_read_status(tool, args) {
            Ok(s) => std::process::ExitCode::from(
                s.code().and_then(|c| u8::try_from(c).ok()).unwrap_or(1),
            ),
            Err(e) => {
                eprintln!("{e}");
                std::process::ExitCode::FAILURE
            }
        }
    }
}

#[path = "org/broadinstitute/hellbender/tools/CompareIntervalLists.rs"]
pub mod compare_interval_lists;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceFileSource.rs"]
pub mod reference_file_source;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceFileSource/native.rs"]
pub mod reference_file_source_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceContext.rs"]
pub mod reference_context;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceContext/native.rs"]
pub mod reference_context_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceContext/memory.rs"]
pub mod reference_context_memory;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/BasicReference.rs"]
pub mod basic_reference;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceDataSource.rs"]
pub mod reference_data_source;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceDataSource/native.rs"]
pub mod reference_data_source_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceMemorySource.rs"]
pub mod reference_memory_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceMemorySource/native.rs"]
pub mod reference_memory_source_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ByteArrayIterator.rs"]
pub mod byte_array_iterator;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ByteArrayIterator/native.rs"]
pub mod byte_array_iterator_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/reference/ReferenceBases.rs"]
pub mod utils_reference_bases;

#[path = "org/broadinstitute/hellbender/tools/walkers/validation/CountFalsePositives.rs"]
pub mod count_false_positives;
#[path = "org/broadinstitute/hellbender/tools/CalculateAverageCombinedAnnotations.rs"]
pub mod calculate_average_combined_annotations;
#[path = "org/broadinstitute/hellbender/tools/walkers/SplitIntervals.rs"]
pub mod split_intervals;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/DataLine.rs"]
mod data_line;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableWriter.rs"]
mod table_writer;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableUtils.rs"]
pub mod table_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableColumnCollection.rs"]
pub mod table_column_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "native-genomicsdb"))]
#[path = "org/broadinstitute/hellbender/utils/SequenceDictionaryUtils.rs"]
mod sequence_dictionary_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureManager.rs"]
pub mod feature_manager;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/FeatureManager/native.rs"]
mod feature_manager_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureContext.rs"]
mod feature_context;
#[path = "org/broadinstitute/hellbender/tools/IndexFeatureFile.rs"]
pub mod index_feature_file;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/ProgressReportingDelegatingCodec.rs"]
mod progress_reporting_delegating_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/gtf/GencodeGTFFieldConstants.rs"]
pub mod gencode_gtf_field_constants;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/gtf/AbstractGtfCodec.rs"]
mod gtf_codec;
#[cfg(feature = "htsjdk-jni")]
pub use gtf_codec::ensembl as ensembl_gtf_codec;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/feature_index_lines.rs"]
mod index_lines;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/refseq/RefSeqCodec.rs"]
pub mod refseq_codec;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/xsvLocatableTable/XsvLocatableTableCodec.rs"]
mod xsv_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/AbstractBCICodec.rs"]
mod bci_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "bridge/feature_codec.rs"]
mod feature_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/BafEvidenceCodec.rs"]
mod baf_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/DepthEvidenceCodec.rs"]
mod rd_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/SplitReadEvidenceCodec.rs"]
mod sr_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/SiteDepthCodec.rs"]
mod sd_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/DiscordantPairEvidenceCodec.rs"]
mod pe_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/copynumber/SimpleCountCodec.rs"]
mod count_codec;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/SimpleCount.rs"]
pub mod simple_count;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/table/TableCodec.rs"]
pub mod table_codec;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/LineIteratorReader.rs"]
pub mod line_iterator_reader;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/codecs/sampileup/SAMPileupCodec.rs"]
mod pileup_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/AnnotatedIntervalCodec.rs"]
mod annotated_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/exceptions/GATKException.rs"]
mod gatk_exception;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/exceptions/UserException.rs"]
mod user_exception;

#[path = "org/broadinstitute/hellbender/utils/help/HelpConstants.rs"]
pub mod help_constants;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/ClassUtils.rs"]
pub mod class_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/RuntimeUtils/native.rs"]
pub mod runtime_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/help/GATKHelpDoclet.rs"]
pub mod gatk_help_doclet;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/help/GATKWDLDoclet.rs"]
pub mod gatk_wdl_doclet;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/CopyNumberProgramGroup.rs"]
pub mod copy_number_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/CoverageAnalysisProgramGroup.rs"]
pub mod coverage_analysis_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/FlowBasedProgramGroup.rs"]
pub mod flow_based_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/MetagenomicsProgramGroup.rs"]
pub mod metagenomics_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/MethylationProgramGroup.rs"]
pub mod methylation_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/ShortVariantDiscoveryProgramGroup.rs"]
pub mod short_variant_discovery_program_group;
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/StructuralVariantDiscoveryProgramGroup.rs"]
pub mod structural_variant_discovery_program_group;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/runtime/RuntimeUtils.rs"]
mod runtime_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/StandardArgumentDefinitions.rs"]
mod standard_argument_definitions;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/CommandLineProgram.rs"]
mod command_line_program;
#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/cmdline/CommandLineProgram/status.rs"]
mod tool_status;
#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/cmdline/ModeArgumentUtils.rs"]
mod mode_argument_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/PrintReadsHeader.rs"]
pub mod print_reads_header;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/GATKTool.rs"]
mod gatk_tool;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/reference/ReferenceUtils.rs"]
mod reference_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/AlignmentAgreesWithHeaderReadFilter.rs"]
mod alignment_agrees_with_header_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/FlowBasedHmerBasedReadFilterHelper.rs"]
mod flow_hmer_helper;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/FlowBasedTPAttributeSymetricReadFilter.rs"]
mod flow_tp_symmetric_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/HmerQualitySymetricReadFilter.rs"]
mod hmer_quality_symmetric_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/AmbiguousBaseReadFilter.rs"]
mod ambiguous_base_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/PedigreeAnnotation.rs"]
pub mod pedigree_annotation;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/flow/FlowAnnotatorBase.rs"]
pub mod flow_annotator_base;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/read/FlowBasedKeyCodec.rs"]
pub mod flow_based_key_codec;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/FlowBasedArgumentCollection.rs"]
pub mod flow_based_argument_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedAlignmentArgumentCollection.rs"]
pub mod flow_based_alignment_argument_collection;
#[cfg(all(feature="jdk-math",feature="htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedHMMEngine.rs"]
pub mod flow_based_hmm_engine;
#[cfg(all(feature="jdk-math",feature="htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedAlignmentLikelihoodEngine.rs"]
pub mod flow_based_alignment_likelihood_engine;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/NGSPlatform.rs"]
pub mod ngs_platform;
#[path = "org/broadinstitute/hellbender/utils/SequencerFlowClass.rs"]
pub mod sequencer_flow_class;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/FlowBasedRead.rs"]
pub mod flow_based_read;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub use pairhmm::flow_based_pair_hmm;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/FlowBasedReadUtils.rs"]
pub mod flow_based_read_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/GATKRead.rs"]
pub mod gatk_read;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/GATKAnnotationArgumentCollection.rs"]
pub mod gatk_annotation_argument_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/DefaultGATKVariantAnnotationArgumentCollection.rs"]
pub mod default_gatk_variant_annotation_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/GATKAnnotationPluginDescriptor.rs"]
pub mod gatk_annotation_plugin_descriptor;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/GATKAnnotationPluginDescriptor/registry.rs"]
mod gatk_annotation_registry;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/GATKAnnotationPluginDescriptor/native.rs"]
mod gatk_annotation_plugin_native;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsAnnotationArgumentCollection.rs"]
pub mod genotype_gvcfs_annotation_argument_collection;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/ReadFilterArgumentDefinitions.rs"]
mod read_filter_argument_definitions;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/GATKReadFilterArgumentCollection.rs"]
mod gatk_read_filter_argument_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/cmdline/GATKPlugin/DefaultGATKReadFilterArgumentCollection.rs"]
mod default_gatk_read_filter_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ExcessiveEndClippedReadFilter.rs"]
mod excessive_end_clipped_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/FlowBasedTPAttributeValidReadFilter.rs"]
mod flow_based_t_p_attribute_valid_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/ReadGroupHasFlowOrderReadFilter.rs"]
mod read_group_has_flow_order_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/flow/WellformedFlowBasedReadFilter.rs"]
mod wellformed_flow_based_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/IntervalOverlapReadFilter.rs"]
mod interval_overlap_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/JexlExpressionReadTagValueFilter.rs"]
mod jexl_expression_read_tag_value_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/LibraryReadFilter.rs"]
mod library_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/MateDistantReadFilter.rs"]
mod mate_distant_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/OverclippedReadFilter.rs"]
mod overclipped_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/PlatformReadFilter.rs"]
mod platform_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/PlatformUnitReadFilter.rs"]
mod platform_unit_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadGroupBlackListReadFilter.rs"]
mod read_group_black_list_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadGroupReadFilter.rs"]
mod read_group_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadNameReadFilter.rs"]
mod read_name_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadStrandFilter.rs"]
mod read_strand_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadTagValueFilter.rs"]
mod read_tag_value_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/SampleReadFilter.rs"]
mod sample_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/SoftClippedReadFilter.rs"]
mod soft_clipped_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ProgressMeter.rs"]
pub mod progress_meter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/LoggingUtils.rs"]
mod logging_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/gcs/BucketUtils.rs"]
mod bucket_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/gcs/BucketUtils/native.rs"]
pub mod bucket_utils_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/config/ConfigFactory.rs"]
mod config_factory;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/config/GATKConfig.rs"]
mod gatk_config;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/config/ConfigFactory/native.rs"]
pub(crate) mod config_factory_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/config/CustomBooleanConverter.rs"]
mod custom_boolean_converter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/config/SystemProperty.rs"]
mod system_property;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureCache.rs"]
pub(crate) mod feature_cache;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/DumpTabixIndex.rs"]
pub mod dump_tabix_index;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/PrintFileDiagnostics.rs"]
pub mod print_file_diagnostics;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/PrintBGZFBlockInformation.rs"]
pub mod print_bgzf_block_information;
#[path = "org/broadinstitute/hellbender/utils/Utils.rs"]
pub mod utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadUtils.rs"]
pub mod read_utils;

#[path = "org/broadinstitute/hellbender/utils/read/CigarUtils.rs"]
pub mod cigar_utils;
#[path = "org/broadinstitute/hellbender/utils/Tail.rs"]
pub mod tail;
#[path = "org/broadinstitute/hellbender/utils/read/AlignmentUtils.rs"]
pub mod alignment_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceUtils.rs"]
pub mod reference_confidence_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceUtils/native.rs"]
pub mod reference_confidence_utils_native;
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceMode.rs"]
pub mod reference_confidence_mode;
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceModel.rs"]
pub mod reference_confidence_model;
#[path = "org/broadinstitute/hellbender/utils/pileup/PileupElement.rs"]
pub mod pileup_element;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/MetricsReadFilter.rs"]
pub(crate) mod metrics_read_filter;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/ReadFilterLibrary.rs"]
pub(crate) mod read_filter_library;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/java_stack_trace.rs"]
mod java_stack_trace;

#[path = "org/broadinstitute/hellbender/utils/Nucleotide.rs"]
pub mod nucleotide;

#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/AllelicCount.rs"]
pub mod allelic_count;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/AnnotateIntervals.rs"]
pub mod annotate_intervals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/PreprocessIntervals.rs"]
pub mod preprocess_intervals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/FilterIntervals.rs"]
pub mod filter_intervals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/CollectReadCounts.rs"]
pub mod collect_read_counts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/CallCopyRatioSegments.rs"]
pub mod call_copy_ratio_segments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/caller/SimpleCopyRatioCaller.rs"]
pub mod simple_copy_ratio_caller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/CopyNumberStandardArgument.rs"]
pub mod copy_number_standard_argument;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SampleMetadata.rs"]
pub mod copy_number_sample_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SimpleSampleMetadata.rs"]
pub mod simple_sample_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SimpleSampleLocatableMetadata/native.rs"]
pub mod simple_sample_locatable_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AbstractSampleLocatableCollection.rs"]
pub mod abstract_sample_locatable_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CopyRatio.rs"]
pub mod copy_ratio;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CopyRatioSegment.rs"]
pub mod copy_ratio_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CalledCopyRatioSegment.rs"]
pub mod called_copy_ratio_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/LegacySegment.rs"]
pub mod legacy_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CalledLegacySegment.rs"]
pub mod called_legacy_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CopyRatioCollection.rs"]
pub mod copy_ratio_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CopyRatioSegmentCollection.rs"]
pub mod copy_ratio_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/ModeledSegment.rs"]
pub mod modeled_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/ModeledSegmentCollection.rs"]
pub mod modeled_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/Decile.rs"]
pub mod decile;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/DecileCollection.rs"]
pub mod decile_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/ParameterEnum.rs"]
pub mod parameter_enum;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/DataCollection.rs"]
pub mod data_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/Parameter.rs"]
pub mod parameter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/ParameterizedState.rs"]
pub mod parameterized_state;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/CopyRatioState.rs"]
pub mod copy_ratio_state;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/CopyRatioSegmentedData.rs"]
pub mod copy_ratio_segmented_data;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/CopyRatioSamplers.rs"]
pub mod copy_ratio_samplers;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/CopyRatioModeller.rs"]
pub mod copy_ratio_modeller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/MultidimensionalModeller.rs"]
pub mod multidimensional_modeller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/ModelSegments.rs"]
pub mod model_segments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/CommandLineProgram/native.rs"]
mod command_line_program_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionGlobalParameters.rs"]
pub mod allele_fraction_global_parameters;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionState.rs"]
pub mod allele_fraction_state;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AllelicCountCollection/native.rs"]
pub mod allelic_count_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionSegmentedData.rs"]
pub mod allele_fraction_segmented_data;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionPrior.rs"]
pub mod allele_fraction_prior;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/SomaticGenotypingArgumentCollection.rs"]
pub mod somatic_genotyping_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/SomaticModelingArgumentCollection.rs"]
pub mod somatic_modeling_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/SomaticSegmentationArgumentCollection.rs"]
pub mod somatic_segmentation_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/genotyping/NaiveHeterozygousPileupGenotypingUtils.rs"]
pub mod naive_heterozygous_pileup_genotyping_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/FunctionCache.rs"]
pub mod function_cache;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionLikelihoods.rs"]
pub mod allele_fraction_likelihoods;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionInitializer.rs"]
pub mod allele_fraction_initializer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionSamplers.rs"]
pub mod allele_fraction_samplers;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionModeller.rs"]
pub mod allele_fraction_modeller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/ParameterizedModel.rs"]
pub mod parameterized_model;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/GibbsSampler.rs"]
pub mod gibbs_sampler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/AbstractSliceSampler.rs"]
pub mod abstract_slice_sampler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/SliceSampler.rs"]
pub mod slice_sampler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/MinibatchSliceSampler.rs"]
pub mod minibatch_slice_sampler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/ParameterSampler.rs"]
pub mod parameter_sampler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/OptimizationUtils/native.rs"]
pub mod optimization_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/CopyRatioParameter.rs"]
pub mod copy_ratio_parameter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/models/AlleleFractionParameter.rs"]
pub mod allele_fraction_parameter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AbstractSampleRecordCollection.rs"]
pub mod abstract_sample_record_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/ParameterDecileCollection.rs"]
pub mod parameter_decile_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CoveragePerContig.rs"]
pub mod coverage_per_contig;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CoveragePerContigCollection.rs"]
pub mod coverage_per_contig_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/DetermineGermlineContigPloidy.rs"]
pub mod determine_germline_contig_ploidy;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/GermlineContigPloidyModelArgumentCollection.rs"]
pub mod germline_contig_ploidy_model_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/HybridADVIArgumentCollection.rs"]
pub mod hybrid_advi_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/GermlineContigPloidyHybridADVIArgumentCollection.rs"]
pub mod germline_contig_ploidy_hybrid_advi_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/GermlineCNVHybridADVIArgumentCollection.rs"]
pub mod germline_cnv_hybrid_advi_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/GermlineCNVCaller.rs"]
pub mod germline_cnv_caller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/GermlineCallingArgumentCollection.rs"]
pub mod germline_calling_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/GermlineDenoisingModelArgumentCollection.rs"]
pub mod germline_denoising_model_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CalledCopyRatioSegmentCollection.rs"]
pub mod called_copy_ratio_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/LegacySegmentCollection.rs"]
pub mod legacy_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CalledLegacySegmentCollection.rs"]
pub mod called_legacy_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/SimpleCountCollection.rs"]
pub mod simple_count_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hdf5/HDF5File.rs"]
mod hdf5_file;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/io/HardThresholdingOutputStream.rs"]
pub mod hard_thresholding_output_stream;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/StreamOutput.rs"]
pub mod stream_output;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/CapturedStreamOutput.rs"]
pub mod captured_stream_output;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProcessOutput.rs"]
pub mod process_output;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ScriptExecutor.rs"]
pub mod script_executor;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/R/RScriptExecutor.rs"]
pub mod r_script_executor;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/R/RScriptExecutorException.rs"]
pub mod r_script_executor_exception;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/python/PythonExecutorBase.rs"]
pub mod python_executor_base;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/python/PythonScriptExecutor.rs"]
pub mod python_script_executor;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/VariantAnnotationsModel.rs"]
pub mod variant_annotations_model;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/VariantAnnotationsModelBackend.rs"]
pub mod variant_annotations_model_backend;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/VariantAnnotationsScorer.rs"]
pub mod variant_annotations_scorer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/PythonVariantAnnotationsModel.rs"]
pub mod python_variant_annotations_model;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/PythonVariantAnnotationsScorer.rs"]
pub mod python_variant_annotations_scorer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/TrainVariantAnnotationsModel.rs"]
pub mod train_variant_annotations_model;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/NVScoreVariants.rs"]
pub mod nv_score_variants;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/TensorType.rs"]
pub mod vqsr_tensor_type;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/ScoreVariantAnnotations.rs"]
pub mod score_variant_annotations;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/clustering/BayesianGaussianMixtureModeller.rs"]
pub mod bayesian_gaussian_mixture_modeller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/BGMMVariantAnnotationsModel.rs"]
pub mod bgmm_variant_annotations_model;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/modeling/BGMMVariantAnnotationsScorer.rs"]
pub mod bgmm_variant_annotations_scorer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/HDF5Utils.rs"]
pub mod hdf5_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/HDF5SimpleCountCollection.rs"]
mod hdf5_simple_count_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/SimpleIntervalCollection.rs"]
pub mod simple_interval_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/CopyNumberFormatsUtils.rs"]
pub mod copy_number_formats_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/Metadata.rs"]
pub mod copy_number_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/LocatableMetadata.rs"]
pub mod locatable_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SimpleLocatableMetadata.rs"]
pub mod simple_locatable_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/annotation/AnnotationKey.rs"]
pub mod annotation_key;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/annotation/AnnotationMap.rs"]
pub mod annotation_map;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/annotation/CopyNumberAnnotations.rs"]
pub mod copy_number_annotations;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/AnnotatedInterval.rs"]
pub mod annotated_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AnnotatedIntervalCollection.rs"]
pub mod annotated_interval_collection;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/copynumber/arguments/CopyNumberArgumentValidationUtils.rs"]
pub mod copy_number_argument_validation_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/param/ParamUtils.rs"]
pub(crate) mod param_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/datacollection/AllelicCountCollector.rs"]
pub mod allelic_count_collector;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AbstractLocatableCollection.rs"]
pub mod abstract_locatable_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AllelicCountCollection.rs"]
pub mod allelic_count_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/AbstractRecordCollection.rs"]
mod abstract_record_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/MetadataUtils.rs"]
mod copy_number_metadata_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/MetadataUtils/native.rs"]
mod copy_number_metadata_utils_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SampleLocatableMetadata.rs"]
pub mod sample_locatable_metadata;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/metadata/SimpleSampleLocatableMetadata.rs"]
pub mod simple_sample_locatable_metadata;

#[path = "org/broadinstitute/hellbender/utils/collections/IndexedSet.rs"]
pub mod indexed_set;

#[path = "org/broadinstitute/hellbender/utils/genotyper/SampleList.rs"]
pub mod sample_list;

#[path = "org/broadinstitute/hellbender/utils/genotyper/IndexedSampleList.rs"]
pub mod indexed_sample_list;

#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/PloidyModel.rs"]
pub mod ploidy_model;

#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/HomogeneousPloidyModel.rs"]
pub mod homogeneous_ploidy_model;

#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/HeterogeneousPloidyModel.rs"]
pub mod heterogeneous_ploidy_model;

#[path = "org/broadinstitute/hellbender/utils/read/ReadConstants.rs"]
pub mod read_constants;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils.rs"]
pub mod gatk_variant_context_utils;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils/native.rs"]
pub mod gatk_variant_context_utils_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/Trilean.rs"]
pub mod trilean;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/VcfUtils.rs"]
pub mod vcf_utils;
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVCFIndexType.rs"]
pub mod gatk_vcf_index_type;
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
#[path="org/broadinstitute/hellbender/utils/variant/VcfUtils/native.rs"]
pub mod vcf_utils_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/VariantFilter.rs"]
pub mod variant_filter;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/VariantIDsVariantFilter.rs"]
pub mod variant_ids_variant_filter;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/VariantTypesVariantFilter.rs"]
pub mod variant_types_variant_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/VariantFilterLibrary.rs"]
pub mod variant_filter_library;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/CountingVariantFilter.rs"]
pub mod counting_variant_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/transformers/VariantTransformer.rs"]
pub mod variant_transformer;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/VariantWalkerBase.rs"]
mod variant_walker_base;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantWalker.rs"]
mod multi_variant_walker;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantDataSource.rs"]
mod multi_variant_data_source;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/CountingReadFilter.rs"]
mod counting_read_filter;
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/ValidateVariants.rs"]
pub mod validate_variants;

#[cfg(any(feature = "htsjdk-jni", feature = "native-genomicsdb"))]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBConstants.rs"]
mod genomicsdb_constants;
#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/JointArguments.rs"]
pub mod joint_arguments;
#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/engine/GATKTool/native.rs"]
pub mod gatk_tool_native;
#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport/native/cli.rs"]
pub mod genomicsdb_import_native_cli;
#[cfg(feature = "native-genomicsdb")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/SampleNameMap/native.rs"]
pub mod sample_name_map_native;
#[cfg(feature = "native-genomicsdb")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport/native.rs"]
pub mod genomicsdb_import_native;
#[cfg(feature = "jvm-free")]
#[path = "../../../GenomicsDB/src/main/rust/org/genomicsdb/reader/GenomicsDBQueryStream.rs"]
pub mod genomicsdb_query_stream;
#[cfg(feature = "jvm-free")]
#[path = "../../../GenomicsDB/src/main/rust/org/genomicsdb/reader/GenomicsDBFeatureReader.rs"]
mod genomicsdb_feature_reader;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GATKGenomicsDBUtils/native.rs"]
pub mod genomicsdb_export;
#[cfg(any(feature = "htsjdk-jni", feature = "native-genomicsdb"))]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport.rs"]
pub mod genomicsdb_import;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport/cli.rs"]
pub mod genomicsdb_import_cli;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport/config.rs"]
pub mod genomicsdb_import_config;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GATKGenomicsDBUtils.rs"]
pub mod gatk_genomicsdb_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/SampleNameMap.rs"]
pub mod sample_name_map;

#[cfg(any(feature = "htsjdk-jni", feature = "native-genomicsdb"))]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBOptions.rs"]
pub mod genomicsdb_options;
#[cfg(any(feature = "htsjdk-jni", feature = "native-genomicsdb"))]
#[path = "org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBArgumentCollection.rs"]
mod genomicsdb_argument_collection;

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/reference/ReferencePair.rs"]
pub mod reference_pair;
#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/reference/ReferenceSequenceTable.rs"]
pub mod reference_sequence_table;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "bridge/BwaMemIndex.rs"]
mod bwa_mem_index;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub use bwa_mem_index::aligner as bwa_mem_aligner;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/utils/bwa/BwaMemIndexCache.rs"]
pub mod bwa_mem_index_cache;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/BwaMemIndexImageCreator.rs"]
pub mod bwa_mem_index_image_creator;
#[cfg(feature = "jvm-free")]
#[path = "bridge/BwaMemAlignment.rs"]
pub mod bwa_mem_alignment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/bwa/BwaMemAlignmentUtils.rs"]
pub mod bwa_mem_alignment_utils;
#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/realignmentfilter/RealignmentArgumentCollection.rs"]
pub mod realignment_argument_collection;
#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/realignmentfilter/RealignmentEngine.rs"]
pub mod realignment_engine;
#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/realignmentfilter/FilterAlignmentArtifacts.rs"]
pub mod filter_alignment_artifacts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/reference/CompareReferences.rs"]
pub mod compare_references;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/alignment/MummerExecutor.rs"]
mod mummer_executor;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/reference/CheckReferenceCompatibility.rs"]
pub mod check_reference_compatibility;

#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "bridge/gkl_bgzf.rs"]
mod gkl_bgzf;

#[path = "org/broadinstitute/hellbender/utils/variant/GATKVCFConstants.rs"]
pub mod gatk_vcf_constants;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/annotation_values.rs"]
pub(crate) mod annotation_values;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/annotation_trace.rs"]
pub(crate) mod annotation_trace;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/ReducibleAnnotationData.rs"]
pub mod reducible_annotation_data;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ChromosomeCounts.rs"]
pub mod chromosome_counts;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/SampleList.rs"]
pub mod annotation_sample_list;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/GenotypeSummaries.rs"]
pub mod genotype_summaries;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/HaplotypeFilteringAnnotation.rs"]
pub mod haplotype_filtering_annotation;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RawGtCount.rs"]
pub mod raw_gt_count;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RawGtCount/native.rs"]
pub mod raw_gt_count_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RMSMappingQuality.rs"]
pub mod rms_mapping_quality;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/StrandOddsRatio.rs"]
pub mod strand_odds_ratio;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.rs"]
pub mod strand_bias_test;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest/native.rs"]
pub mod strand_bias_test_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/FisherExactTest/native.rs"]
pub mod fisher_exact_test_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/FisherExactTest.rs"]
pub mod fisher_exact_test;
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/FisherStrand.rs"]
pub mod fisher_strand;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/GatherPileupSummaries.rs"]
pub mod gather_pileup_summaries;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/PileupSummary.rs"]
pub mod pileup_summary;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableReader.rs"]
mod table_reader;

#[path = "org/broadinstitute/hellbender/utils/pileup/ReadPileup.rs"]
pub mod read_pileup;

#[cfg(feature="htsjdk-jni")]
#[path="org/broadinstitute/hellbender/utils/variant/writers/ShardingVCFWriter.rs"]
mod sharding_vcf_writer;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ShardingVCFWriter/native.rs"]
pub(crate) mod sharding_vcf_writer_native;
#[cfg(feature="htsjdk-jni")]
#[path="org/broadinstitute/hellbender/utils/variant/writers/IntervalFilteringVcfWriter.rs"]
mod interval_filtering_vcf_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/IntervalFilteringVcfWriter/native.rs"]
pub(crate) mod interval_filtering_vcf_writer_native;
#[path="org/broadinstitute/hellbender/tools/walkers/variantutils/UpdateVCFSequenceDictionary.rs"]
pub mod update_vcf_sequence_dictionary;

#[path="org/broadinstitute/hellbender/tools/walkers/validation/RemoveNearbyIndels.rs"]
pub mod remove_nearby_indels;
#[cfg(any(feature = "jdk-math", feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/MathUtils.rs"]
pub mod math_utils;
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/AnnotateVcfWithExpectedAlleleFraction.rs"]
pub mod annotate_vcf_with_expected_allele_fraction;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/MixingFraction.rs"]
pub mod mixing_fraction;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/record_table.rs"]
mod record_table;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationRecord.rs"]
pub mod contamination_record;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/MinorAlleleFractionRecord.rs"]
pub mod minor_allele_fraction_record;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/MappingQualityRankSumTest.rs"]
pub mod mapping_quality_rank_sum_test;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AlleleSpecificAnnotationData.rs"]
pub mod allele_specific_annotation_data;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/contamination_math.rs"]
mod contamination_math;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/OptimizationUtils.rs"]
mod optimization_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationModel.rs"]
pub mod contamination_model;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationSegmenter.rs"]
pub mod contamination_segmenter;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/CalculateContamination.rs"]
pub mod calculate_contamination;

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/optimization/PersistenceOptimizer.rs"]
pub(crate) mod persistence_optimizer;

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/segmentation/KernelSegmenter.rs"]
pub(crate) mod kernel_segmenter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/segmentation/MultisampleMultidimensionalKernelSegmenter.rs"]
pub mod multisample_multidimensional_kernel_segmenter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ExcessHet.rs"]
pub mod excess_het;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ExcessHet/native.rs"]
pub mod excess_het_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/GenotypeUtils/native.rs"]
pub mod genotype_utils_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/raw_gt_types.rs"]
pub(crate) mod raw_gt_types;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/Coverage.rs"]
pub mod coverage;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/Coverage/native.rs"]
pub mod coverage_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/genotyper/AlleleLikelihoods.rs"]
pub mod allele_likelihoods;

#[cfg(any(feature = "htsjdk-jni",feature="jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/BaseQualityRankSumTest.rs"]
pub mod base_quality_rank_sum_test;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ReferenceBases.rs"]
pub mod reference_bases;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/TandemRepeat.rs"]
pub mod tandem_repeat;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/TandemRepeat/native.rs"]
pub mod tandem_repeat_native;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/MappingQualityZero.rs"]
pub mod mapping_quality_zero;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/CountNs.rs"]
pub mod count_ns;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/MappingQuality.rs"]
pub mod mapping_quality;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/PerAlleleAnnotation.rs"]
pub mod per_allele_annotation;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/BaseQualityHistogram.rs"]
pub mod base_quality_histogram;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/AS_StrandBiasMutectAnnotation.rs"]
pub mod as_strand_bias_mutect_annotation;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/FragmentLength.rs"]
pub mod fragment_length;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/BaseQuality.rs"]
pub mod base_quality;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ReadPosition.rs"]
pub mod read_position;

#[cfg(any(feature = "htsjdk-jni",feature="jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ReadPosRankSumTest.rs"]
pub mod read_pos_rank_sum_test;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth.rs"]
pub mod qual_by_depth;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/AnnotationUtils/native.rs"]
pub mod annotation_utils_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/StrandBiasUtils/native.rs"]
pub mod strand_bias_utils_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ChromosomeCounts/native.rs"]
pub mod chromosome_counts_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/QualByDepth/native.rs"]
pub mod qual_by_depth_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_QualByDepth/native.rs"]
pub mod as_qual_by_depth_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/HeterozygosityCalculator/native.rs"]
mod heterozygosity_calculator_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_InbreedingCoeff/native.rs"]
mod as_inbreeding_coeff_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_RMSMappingQuality/native.rs"]
mod as_rms_mapping_quality_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_StandardAnnotation.rs"]
mod as_standard_annotation;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AlleleSpecificAnnotation.rs"]
mod allele_specific_annotation;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/ReducibleAnnotation.rs"]
mod reducible_annotation;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_BaseQualityRankSumTest.rs"]
mod as_base_quality_rank_sum_test;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_MappingQualityRankSumTest.rs"]
mod as_mapping_quality_rank_sum_test;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_ReadPosRankSumTest.rs"]
mod as_read_pos_rank_sum_test;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_RankSumTest/native.rs"]
mod as_rank_sum_test_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_FisherStrand.rs"]
mod as_fisher_strand;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_StrandOddsRatio.rs"]
mod as_strand_odds_ratio;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_StrandBiasTest/native.rs"]
mod as_strand_bias_test_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RMSMappingQuality/native.rs"]
pub mod rms_mapping_quality_native;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/InbreedingCoeff.rs"]
pub mod inbreeding_coeff;
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_InbreedingCoeff.rs"]
pub mod as_inbreeding_coeff;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/AlleleFraction.rs"]
pub mod allele_fraction;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/UniqueAltReadCount.rs"]
pub mod unique_alt_read_count;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/OriginalAlignment.rs"]
pub mod original_alignment;

#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/DepthPerAlleleBySample.rs"]
pub mod depth_per_allele_by_sample;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/DepthPerAlleleBySample/native.rs"]
pub mod depth_per_allele_by_sample_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/FragmentDepthPerAlleleBySample.rs"]
pub mod fragment_depth_per_allele_by_sample;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/OrientationBiasReadCounts.rs"]
pub mod orientation_bias_read_counts;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/DepthPerSampleHC.rs"]
pub mod depth_per_sample_hc;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/DepthPerSampleHC/native.rs"]
pub mod depth_per_sample_hc_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasBySample.rs"]
pub mod strand_bias_by_sample;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasBySample/native.rs"]
pub mod strand_bias_by_sample_native;
#[path = "org/broadinstitute/hellbender/utils/GenotypeCounts.rs"]
pub mod genotype_counts;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/GenotypeUtils.rs"]
pub mod genotype_utils;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs.rs"]
pub mod genotype_gvcfs;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine.rs"]
pub mod genotype_gvcfs_engine;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine/native.rs"]
pub mod genotype_gvcfs_engine_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine/header.rs"]
pub mod genotype_gvcfs_header_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/native.rs"]
pub mod genotype_gvcfs_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFsEngine/regenotype.rs"]
pub mod genotype_gvcfs_regenotype_native;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine/native.rs"]
pub mod genotyping_engine_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingEngine.rs"]
pub mod genotyping_engine;

#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/OutputMode.rs"]
pub mod output_mode;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/MinimalGenotypingEngine.rs"]
pub mod minimal_genotyping_engine;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/HeterozygosityCalculator.rs"]
pub mod heterozygosity_calculator;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/NuMTFilterTool.rs"]
pub mod numt_filter_tool;
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/CreateSomaticPanelOfNormals.rs"]
pub mod create_somatic_panel_of_normals;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/BetaDistributionShape.rs"]
pub mod beta_distribution_shape;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/ArtifactState.rs"]
pub mod artifact_state;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/F1R2FilterConstants.rs"]
pub mod f1r2_filter_constants;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/F1R2FilterUtils.rs"]
pub mod f1r2_filter_utils;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/ArtifactPrior.rs"]
pub mod artifact_prior;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/ArtifactPriorCollection.rs"]
pub mod artifact_prior_collection;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/LearnReadOrientationModelEngine.rs"]
pub mod learn_read_orientation_model_engine;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/ReadOrientation.rs"]
pub mod read_orientation;
#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/AltSiteRecord.rs"]
pub mod alt_site_record;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/LearnReadOrientationModel.rs"]
pub mod learn_read_orientation_model;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/LearnReadOrientationModelCLI.rs"]
pub mod learn_read_orientation_model_cli;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/LearnReadOrientationModel/native.rs"]
pub mod learn_read_orientation_model_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/LearnReadOrientationModelEngine/native.rs"]
pub mod learn_read_orientation_model_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/CollectF1R2Counts.rs"]
pub mod collect_f1r2_counts;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/CollectF1R2CountsArgumentCollection.rs"]
mod collect_f1r2_counts_argument_collection;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/F1R2CountsCollector/native.rs"]
mod f1r2_counts_collector_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/DepthOneHistograms.rs"]
mod depth_one_histograms;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/LocusWalker.rs"]
pub mod locus_walker;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/Mutect2Engine.rs"]
pub mod mutect2_engine;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2FilteringEngine.rs"]
pub mod mutect2_filtering_engine;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/LocusWalkerCLI.rs"]
mod locus_walker_cli;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/GetNormalArtifactDataCLI.rs"]
pub mod get_normal_artifact_data_cli;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/CalculateContaminationCLI.rs"]
pub mod calculate_contamination_cli;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/GetPileupSummariesCLI.rs"]
pub mod get_pileup_summaries_cli;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/BetaBinomialDistribution.rs"]
pub mod beta_binomial_distribution;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/cluster_math.rs"]
mod cluster_math;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2AlleleFilter.rs"]
pub mod mutect2_allele_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/AlleleFilterUtils.rs"]
pub mod allele_filter_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/AlleleFilterUtils/native.rs"]
pub mod allele_filter_utils_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/AnnotationUtils.rs"]
pub mod annotation_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVCFHeaderLines.rs"]
pub mod gatk_vcf_header_lines;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/numt_diagnostics.rs"]
mod numt_diagnostics;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/LeftAlignAndTrimVariants.rs"]
pub mod left_align_and_trim_variants;
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
#[path="org/broadinstitute/hellbender/tools/walkers/variantutils/LeftAlignAndTrimVariants/native.rs"]
pub mod left_align_and_trim_variants_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/barclay_scalar.rs"]
mod barclay_scalar;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/SplitCRAM.rs"]
pub mod split_cram;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/BaseQualityFilter.rs"]
pub mod base_quality_filter;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ReadPositionFilter.rs"]
pub mod read_position_filter;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/NRatioFilter.rs"]
pub mod n_ratio_filter;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/MinAlleleFractionFilter.rs"]
pub mod min_allele_fraction_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilteringOutputStats.rs"]
pub mod filtering_output_stats;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ThresholdCalculator.rs"]
pub mod threshold_calculator;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ClusteredEventsFilter.rs"]
pub mod clustered_events_filter;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/MultiallelicFilter.rs"]
pub mod multiallelic_filter;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FragmentLengthFilter.rs"]
pub mod fragment_length_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/SelectVariants.rs"]
pub mod select_variants;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/filters/NotOpticalDuplicateReadFilter.rs"]
mod not_optical_duplicate_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/MultiplePassVariantWalker.rs"]
pub mod multiple_pass_variant_walker;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/TwoPassVariantWalker.rs"]
pub mod two_pass_variant_walker;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/VariantContextGetters.rs"]
pub mod variant_context_getters;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/VariantContextGetters/native.rs"]
pub mod variant_context_getters_native;

#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/MTLowHeteroplasmyFilterTool.rs"]
pub mod mt_low_heteroplasmy_filter_tool;

#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/FilterVariantTranches.rs"]
pub mod filter_variant_tranches;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/FilterVariantTranches/native.rs"]
pub mod filter_variant_tranches_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/VariantWalkerBase/native.rs"]
mod variant_walker_base_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/RemoveNearbyIndels/native.rs"]
pub mod remove_nearby_indels_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/UpdateVCFSequenceDictionary/native.rs"]
pub mod update_vcf_sequence_dictionary_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/AnnotateVcfWithExpectedAlleleFraction/native.rs"]
pub mod annotate_expected_allele_fraction_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/MTLowHeteroplasmyFilterTool/native.rs"]
pub mod mt_low_heteroplasmy_filter_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/NuMTFilterTool/native.rs"]
pub mod numt_filter_tool_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/BetaBinomialDistribution/native.rs"]
pub mod beta_binomial_distribution_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/CreateSomaticPanelOfNormals/native.rs"]
pub mod create_somatic_panel_of_normals_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/Mutect2Engine/native.rs"]
pub mod mutect2_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/CalculateAverageCombinedAnnotations/native.rs"]
pub mod calculate_average_combined_annotations_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/ValidateVariants/native.rs"]
pub mod validate_variants_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable/native.rs"]
pub mod variants_to_table_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/CompareIntervalLists/native.rs"]
pub mod compare_interval_lists_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/SplitIntervals/native.rs"]
pub mod split_intervals_native;


#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2AlleleFilter/native.rs"]
pub mod mutect2_allele_filter_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/clustering/AlleleFractionCluster.rs"]
pub mod allele_fraction_cluster;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/clustering/BetaBinomialCluster.rs"]
pub mod beta_binomial_cluster;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/clustering/BinomialCluster.rs"]
pub mod binomial_cluster;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/clustering/Datum.rs"]
pub mod somatic_datum;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/clustering/SomaticClusteringModel.rs"]
pub mod somatic_clustering_model;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/SomaticLikelihoodsEngine.rs"]
pub mod somatic_likelihoods_engine;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/TumorEvidenceFilter.rs"]
pub mod tumor_evidence_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ContaminationFilter/native.rs"]
pub mod contamination_filter_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/GermlineFilter.rs"]
pub mod germline_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/PolymeraseSlippageFilter.rs"]
pub mod polymerase_slippage_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/StrandArtifactFilter.rs"]
pub mod strand_artifact_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/M2FiltersArgumentCollection.rs"]
pub mod m2_filters_argument_collection;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/readorientation/ArtifactPriorCollection/native.rs"]
pub mod artifact_prior_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ReadOrientationFilter.rs"]
pub mod read_orientation_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/PerAlleleCollection.rs"]
pub mod per_allele_collection;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/SomaticRefVsAnyResult.rs"]
pub mod somatic_ref_vs_any_result;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/SomaticReferenceConfidenceModel.rs"]
pub mod somatic_reference_confidence_model;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/NormalArtifactFilter.rs"]
pub mod normal_artifact_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/SomaticGenotypingEngine.rs"]
pub mod somatic_genotyping_engine;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/M2ArgumentCollection.rs"]
pub mod m2_argument_collection;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/downsampling/MutectDownsampler.rs"]
pub mod mutect_downsampler;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/SubsettedLikelihoodMatrix.rs"]
pub mod subsetted_likelihood_matrix;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilteredHaplotypeFilter.rs"]
pub mod filtered_haplotype_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ThresholdCalculator/native.rs"]
pub mod threshold_calculator_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilterStats.rs"]
pub mod filter_stats;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilteringOutputStats/native.rs"]
pub mod filtering_output_stats_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ErrorProbabilities.rs"]
pub mod error_probabilities;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/ErrorType.rs"]
pub mod mutect_error_type;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2Filter.rs"]
pub mod mutect2_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2VariantFilter.rs"]
pub mod mutect2_variant_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/HardFilter.rs"]
pub mod hard_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/HardAlleleFilter.rs"]
pub mod hard_allele_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2FilteringEngine/native.rs"]
pub mod mutect2_filtering_engine_native;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilterMutectCalls.rs"]
pub mod filter_mutect_calls;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/MappingQualityFilter.rs"]
pub mod mapping_quality_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/DuplicatedAltReadFilter.rs"]
pub mod duplicated_alt_read_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/PanelOfNormalsFilter.rs"]
pub mod panel_of_normals_filter;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/filtering/StrictStrandBiasFilter.rs"]
pub mod strict_strand_bias_filter;


#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVCFHeaderLines/native.rs"]
mod gatk_vcf_header_lines_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/IndexUtils/native.rs"]
mod index_utils_native;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/filters/VariantFiltration.rs"]
pub mod variant_filtration;
#[cfg(feature="htsjdk-jni")]
#[path="org/broadinstitute/hellbender/tools/walkers/vqsr/GatherTranches.rs"]
pub mod gather_tranches;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/GatherTranches/native.rs"]
pub mod gather_tranches_native;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantRecalibratorArgumentCollection.rs"]
mod variant_recalibrator_argument_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path="org/broadinstitute/hellbender/tools/walkers/vqsr/VQSLODTranche.rs"]
mod vqslod_tranche;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path="org/broadinstitute/hellbender/tools/walkers/vqsr/TruthSensitivityTranche.rs"]
mod truth_sensitivity_tranche;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path="org/broadinstitute/hellbender/tools/walkers/vqsr/Tranche.rs"]
mod tranche;

#[cfg(feature="htsjdk-jni")]
#[path="org/broadinstitute/hellbender/utils/text/XReadLines.rs"]
mod x_read_lines;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/MutectStats.rs"]
pub mod mutect_stats;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/MergeMutectStats.rs"]
pub mod merge_mutect_stats;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/NormalArtifactRecord.rs"]
pub mod normal_artifact_record;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/GatherNormalArtifactData.rs"]
pub mod gather_normal_artifact_data;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/PrintReads.rs"]
pub mod print_reads;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/AddOriginalAlignmentTags.rs"]
pub mod add_original_alignment_tags;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/UnmarkDuplicates.rs"]
pub mod unmark_duplicates;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/RevertBaseQualityScores.rs"]
pub mod revert_base_quality_scores;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/FixMisencodedBaseQualityReads.rs"]
mod fix_misencoded_base_quality_reads;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/transformers/MisencodedBaseQualityReadTransformer.rs"]
mod misencoded_base_quality_read_transformer;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/SplitReads.rs"]
mod split_reads;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/SAMFileGATKReadWriter.rs"]
mod sam_file_gatk_read_writer;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/instance_method.rs"]
mod instance_method;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/commons_binomial.rs"]
mod commons_binomial;
#[cfg(any(feature = "htsjdk-jni", feature = "native-genotypes"))]
#[path = "org/broadinstitute/hellbender/utils/CompressedDataList.rs"]
mod compressed_data_list;
#[cfg(any(feature = "htsjdk-jni", feature = "native-genotypes"))]
#[path = "org/broadinstitute/hellbender/utils/Histogram.rs"]
mod histogram;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_RankSumTest.rs"]
pub mod as_rank_sum_test;
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RankSumTest/native.rs"]
pub mod rank_sum_test_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/RankSumTest.rs"]
pub mod rank_sum_test;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/ClippingRankSumTest.rs"]
pub mod clipping_rank_sum_test;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/LikelihoodRankSumTest.rs"]
pub mod likelihood_rank_sum_test;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_RMSMappingQuality.rs"]
pub mod as_rms_mapping_quality;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_StrandBiasTest.rs"]
pub mod as_strand_bias_test;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/StrandBiasUtils.rs"]
mod strand_bias_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/VariantAnnotatorEngine.rs"]
pub mod variant_annotator_engine;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/VariantAnnotatorEngine/native.rs"]
pub mod variant_annotator_engine_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/VariantOverlapAnnotator.rs"]
pub mod variant_overlap_annotator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AFCalculationResult.rs"]
pub mod af_calculation_result;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.rs"]
pub mod allele_frequency_calculator;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/MathUtils/native.rs"]
pub mod math_utils_native;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/NaturalLogUtils/native.rs"]
pub mod natural_log_utils_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AFCalculationResult/native.rs"]
pub mod af_calculation_result_native;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator/native.rs"]
pub mod allele_frequency_calculator_native;

#[cfg(any(feature = "jdk-math", feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/QualityUtils.rs"]
pub mod quality_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/NaturalLogUtils.rs"]
pub mod natural_log_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AS_QualByDepth.rs"]
pub mod as_qual_by_depth;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAssignmentMethod.rs"]
pub mod genotype_assignment_method;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/variant/HomoSapiensConstants.rs"]
pub mod homo_sapiens_constants;

#[cfg(any(feature = "htsjdk-jni", feature = "gkl-bgzf"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeCalculationArgumentCollection.rs"]
pub mod genotype_calculation_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/StandardCallerArgumentCollection.rs"]
pub mod standard_caller_argument_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/cli.rs"]
pub mod genotype_gvcfs_cli;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/LIBSDownsamplingInfo.rs"]
pub mod libs_downsampling_info;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/engine/TraversalParameters.rs"]
pub mod traversal_parameters;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ReadCachingIterator.rs"]
pub mod read_caching_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/SamReaderQueryingIterator.rs"]
pub mod sam_reader_querying_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ReadFilteringIterator.rs"]
pub mod read_filtering_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ReadTransformingIterator.rs"]
pub mod read_transforming_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/ReadsDownsamplingIterator.rs"]
pub mod reads_downsampling_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/DownsampleType.rs"]
pub mod downsample_type;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/DownsamplingMethod.rs"]
pub mod downsampling_method;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/Downsampler.rs"]
pub mod downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/ReadsDownsampler.rs"]
pub mod reads_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/PassThroughDownsampler.rs"]
pub mod pass_through_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/FractionalDownsampler.rs"]
pub mod fractional_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/PositionalDownsampler.rs"]
pub mod positional_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadCoordinateComparator.rs"]
pub mod read_coordinate_comparator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/ReservoirDownsampler.rs"]
pub mod reservoir_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/LevelingDownsampler.rs"]
pub mod leveling_downsampler;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/AlleleBiasedDownsamplingUtils.rs"]
pub mod allele_biased_downsampling_utils;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/AlignmentStateMachine/cursor.rs"]
mod alignment_cursor;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/AlignmentStateMachine.rs"]
pub mod alignment_state_machine;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/PerSampleReadStateManager.rs"]
pub mod per_sample_read_state_manager;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/SamplePartitioner.rs"]
pub mod sample_partitioner;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/ReadStateManager.rs"]
pub mod read_state_manager;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/AlignmentContextIteratorBuilder.rs"]
pub mod alignment_context_iterator_builder;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/LocusIteratorByState.rs"]
pub mod locus_iterator_by_state;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/LocusIteratorByState/activity.rs"]
pub mod locus_read_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/GetNormalArtifactData.rs"]
pub mod get_normal_artifact_data;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/IntervalOverlappingIterator.rs"]
pub(crate) mod interval_overlapping_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/IntervalLocusIterator.rs"]
pub mod interval_locus_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/ShardedIntervalIterator.rs"]
pub mod sharded_interval_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/IntervalAlignmentContextIterator.rs"]
pub(crate) mod interval_alignment_context_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFBlock.rs"]
pub mod gvcf_block;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/HomRefBlock.rs"]
pub mod hom_ref_block;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFBlockCombiner.rs"]
pub mod gvcf_block_combiner;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFWriter.rs"]
pub mod gvcf_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFWriter/native.rs"]
pub mod gvcf_writer_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/TLODBlock.rs"]
pub mod tlod_block;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/SomaticGVCFBlockCombiner.rs"]
pub mod somatic_gvcf_block_combiner;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/SomaticGVCFWriter.rs"]
pub mod somatic_gvcf_writer;

#[cfg(any(feature = "htsjdk-jni", feature = "gkl-bgzf"))]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ReblockingOptions.rs"]
pub mod reblocking_options;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ReblockingGVCFBlockCombiner/native.rs"]
pub(crate) mod reblocking_gvcf_block_combiner_native;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ReblockingGVCFWriter/native.rs"]
pub(crate) mod reblocking_gvcf_writer_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ReblockingGVCFBlockCombiner.rs"]
pub mod reblocking_gvcf_block_combiner;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/ReblockingGVCFWriter.rs"]
pub mod reblocking_gvcf_writer;

#[cfg(any(feature = "htsjdk-jni", feature = "gkl-bgzf"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/ReblockGVCF.rs"]
pub mod reblock_gvcf;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFBlockCombiningIterator.rs"]
pub mod gvcf_block_combining_iterator;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/PushToPullIterator.rs"]
pub mod push_to_pull_iterator;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/iterators/PushPullTransformer.rs"]
pub mod push_pull_transformer;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/PosteriorProbabilitiesUtils.rs"]
pub mod posterior_probabilities_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegion.rs"]
pub mod assembly_region;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegion/native.rs"]
pub mod assembly_region;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub use assembly_region::trim as assembly_region_native;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionEvaluator.rs"]
pub mod assembly_region_evaluator;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/ActivityProfileStateIterator.rs"]
pub mod activity_profile_state_iterator;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionFromActivityProfileStateIterator.rs"]
pub mod assembly_region_from_activity_profile_state_iterator;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/activityprofile/ActivityProfileStateRange.rs"]
pub mod activity_profile_state_range;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/ReadlessAssemblyRegion.rs"]
pub mod readless_assembly_region;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/downsampling/PositionalDownsampler/native.rs"]
pub mod positional_downsampler_native;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/downsampling/ReadsDownsamplingIterator/native.rs"]
pub mod reads_downsampling_iterator_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/iterators/PushToPullIterator/native.rs"]
pub mod push_to_pull_iterator_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/iterators/PushPullTransformer/native.rs"]
pub mod push_pull_transformer_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionWalker/native.rs"]
pub mod assembly_region_walker_native;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/DownsampleableSparkReadShard.rs"]
pub mod downsampleable_spark_read_shard;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/AssemblyRegionWalkerContext.rs"]
pub mod assembly_region_walker_context;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/FindAssemblyRegionsSpark.rs"]
pub mod find_assembly_regions_spark;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionIterator.rs"]
pub mod assembly_region_iterator;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionIterator/native.rs"]
pub mod assembly_region_iterator;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/AssemblyRegionReadShardArgumentCollection.rs"]
pub mod assembly_region_read_shard_argument_collection;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/AssemblyRegionWalkerSpark.rs"]
pub mod assembly_region_walker_spark;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/ReadWalkerContext.rs"]
pub mod read_walker_context;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/ReadWalkerSpark.rs"]
pub mod read_walker_spark;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/IntervalWalkerContext.rs"]
pub mod interval_walker_context;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/spark/IntervalWalkerSpark.rs"]
pub mod interval_walker_spark;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/engine/AlignmentAndReferenceContext.rs"]
pub mod alignment_and_reference_context;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/activityprofile/ActivityProfile.rs"]
pub mod activity_profile;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/activityprofile/ActivityProfileState.rs"]
pub mod activity_profile_state;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/activityprofile/BandPassActivityProfile.rs"]
pub mod band_pass_activity_profile;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/Event.rs"]
pub mod haplotype_event;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/Event/native.rs"]
pub mod haplotype_event_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/Haplotype.rs"]
pub mod haplotype;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/Haplotype/native.rs"]
pub mod haplotype_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/FlowBasedHaplotype.rs"]
pub mod flow_based_haplotype;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/EventMap.rs"]
pub mod haplotype_event_map;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/haplotype/EventMap/native.rs"]
pub mod haplotype_event_map_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerEngine.rs"]
pub mod haplotype_caller_engine;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerEngine/native.rs"]
pub mod haplotype_caller_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/text/XReadLines/native.rs"]
pub mod x_read_lines_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/downsampling/AlleleBiasedDownsamplingUtils/native.rs"]
pub mod allele_biased_downsampling_utils_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/StandardCallerArgumentCollection/native.rs"]
pub mod standard_caller_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/IUPACReadTransformer/native.rs"]
pub mod iupac_read_transformer_native;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/RampBase.rs"]
pub mod ramp_base;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/RampUtils.rs"]
pub mod ramp_utils;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/OffRampBase.rs"]
pub mod off_ramp_base;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/AssemblerOffRamp.rs"]
pub mod assembler_off_ramp;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/PreFilterOffRamp.rs"]
pub mod pre_filter_off_ramp;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/OnRampBase.rs"]
pub mod on_ramp_base;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/PostAssemblerOnRamp.rs"]
pub mod post_assembler_on_ramp;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ramps/PostFilterOnRamp.rs"]
pub mod post_filter_on_ramp;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/RampedHaplotypeCallerArgumentCollection.rs"]
pub mod ramped_haplotype_caller_argument_collection;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/RampedHaplotypeCallerEngine.rs"]
pub mod ramped_haplotype_caller_engine;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/RampedHaplotypeCaller.rs"]
pub mod ramped_haplotype_caller;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.rs"]
pub mod haplotype_caller_argument_collection;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCaller.rs"]
pub mod haplotype_caller;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCaller/native.rs"]
pub(crate) mod haplotype_caller_native;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/HaplotypeBAMDestination.rs"]
pub mod haplotype_bam_destination;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/HaplotypeBAMDestination/native.rs"]
pub mod haplotype_bam_destination_native;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/SAMFileDestination.rs"]
pub mod sam_file_destination;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/SAMFileDestination/native.rs"]
pub mod sam_file_destination_native;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/HaplotypeBAMWriter.rs"]
pub mod haplotype_bam_writer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/HaplotypeBAMWriter/native.rs"]
pub mod haplotype_bam_writer_native;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AlleleLikelihoodWriter.rs"]
pub mod allele_likelihood_writer;

#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AlleleLikelihoodWriter/native.rs"]
pub(crate) mod allele_likelihood_writer_native;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ConciseAlleleLikelihoodWriter.rs"]
pub mod concise_allele_likelihood_writer;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/FlowPairHMMAlignReadsToHaplotypes.rs"]
pub mod flow_pair_hmm_align_reads_to_haplotypes;
#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/SeriesStats.rs"]
pub mod series_stats;
#[cfg(any(feature = "jvm-free", all(feature = "htsjdk-jni", feature = "jdk-math")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/AddFlowSNVQualityArgumentCollection.rs"]
pub mod add_flow_snv_quality_argument_collection;
#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/AddFlowSNVQuality.rs"]
pub mod add_flow_snv_quality;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AlleleFiltering.rs"]
pub mod allele_filtering;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/AddFlowSNVQuality/cli.rs"]
pub mod add_flow_snv_quality_cli;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AlleleFilteringHC.rs"]
pub mod allele_filtering_hc;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/InverseAllele.rs"]
pub mod inverse_allele;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/OccurrenceMatrix.rs"]
pub mod occurrence_matrix;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCaller/cli.rs"]
pub mod haplotype_caller_cli;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine.rs"]
pub mod haplotype_caller_genotyping_engine;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine/native.rs"]
pub mod haplotype_caller_genotyping_engine_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/CalledHaplotypes.rs"]
pub mod called_haplotypes;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/CalledHaplotypes/native.rs"]
pub mod called_haplotypes_native;

#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReferenceConfidenceResult.rs"]
pub mod reference_confidence_result;
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/RefVsAnyResult.rs"]
pub mod ref_vs_any_result;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/engine/AlignmentContext.rs"]
pub mod alignment_context;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/engine/AssemblyRegionWalker.rs"]
pub mod assembly_region_walker;
#[cfg(any(feature = "jvm-free",all(feature = "htsjdk-jni", feature = "jdk-math")))]
#[path = "org/broadinstitute/hellbender/engine/spark/AssemblyRegionArgumentCollection.rs"]
pub mod assembly_region_argument_collection;
#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/engine/MultiIntervalLocalReadShard.rs"]
mod multi_interval_local_read_shard;
#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/transformers/IUPACReadTransformer.rs"]
pub mod iupac_read_transformer;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/transformers/DRAGENMappingQualityReadTransformer.rs"]
pub mod dragen_mapping_quality_read_transformer;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/read/CigarBuilder.rs"]
mod cigar_builder;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/clipping/ClippingOp.rs"]
mod clipping_op;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/clipping/ReadClipper.rs"]
mod read_clipper;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/fragments/FragmentCollection.rs"]
mod fragment_collection;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/fragments/FragmentUtils.rs"]
mod fragment_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.rs"]
pub mod assembly_based_caller_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils/native.rs"]
pub mod assembly_based_caller_utils_native;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReadErrorCorrector.rs"]
pub mod read_error_corrector;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PileupReadErrorCorrector.rs"]
pub mod pileup_read_error_corrector;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerArgumentCollection.rs"]
pub mod assembly_based_caller_argument_collection;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/Kmer.rs"]
pub mod kmer;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/KMerCounter.rs"]
pub mod kmer_counter;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/NearbyKmerErrorCorrector.rs"]
pub mod nearby_kmer_error_corrector;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/BaseEdge.rs"]
pub mod base_edge;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/MultiSampleEdge.rs"]
pub mod multi_sample_edge;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/BaseVertex.rs"]
pub mod base_vertex;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/SeqVertex.rs"]
pub mod seq_vertex;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/MultiDeBruijnVertex.rs"]
pub mod multi_de_bruijn_vertex;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/BaseGraph.rs"]
pub mod base_graph;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/GraphUtils.rs"]
pub mod graph_utils;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/ReadThreadingGraph.rs"]
pub mod read_threading_graph;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/AbstractReadThreadingGraph.rs"]
pub mod abstract_read_threading_graph;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/JunctionTreeLinkedDeBruijnGraph.rs"]
pub mod junction_tree_linked_de_bruijn_graph;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/JTBestHaplotype.rs"]
pub mod jt_best_haplotype;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/JunctionTreeKBestHaplotypeFinder.rs"]
pub mod junction_tree_k_best_haplotype_finder;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/KmerSearchableGraph.rs"]
pub mod kmer_searchable_graph;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/Path.rs"]
pub mod path;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/ChainPruner.rs"]
pub mod chain_pruner;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/LowWeightChainPruner.rs"]
pub mod low_weight_chain_pruner;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/AdaptiveChainPruner.rs"]
pub mod adaptive_chain_pruner;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/IntToDoubleFunctionCache.rs"]
pub mod int_to_double_function_cache;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/DigammaCache.rs"]
pub mod digamma_cache;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/ReadThreadingAssembler.rs"]
pub mod read_threading_assembler;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReadThreadingAssemblerArgumentCollection.rs"]
pub mod read_threading_assembler_argument_collection;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerArgumentCollection/native.rs"]
pub mod assembly_based_caller_argument_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerReadThreadingAssemblerArgumentCollection.rs"]
pub mod haplotype_caller_read_threading_assembler_argument_collection;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyResult.rs"]
pub mod assembly_result;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyResultSet.rs"]
pub mod assembly_result_set;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyResultSet/native.rs"]
pub mod assembly_result_set_native;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/LongHomopolymerHaplotypeCollapsingEngine.rs"]
pub mod long_homopolymer_haplotype_collapsing_engine;

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyRegionTrimmer.rs"]
pub mod assembly_region_trimmer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyRegionTrimmer/native.rs"]
pub mod assembly_region_trimmer_native;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/SeqGraph.rs"]
pub mod seq_graph;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/VertexBasedTransformer.rs"]
pub mod vertex_based_transformer;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/MergeDiamonds.rs"]
pub mod merge_diamonds;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/MergeTails.rs"]
pub mod merge_tails;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/SharedVertexSequenceSplitter.rs"]
pub mod shared_vertex_sequence_splitter;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/CommonSuffixSplitter.rs"]
pub mod common_suffix_splitter;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/SplitCommonSuffices.rs"]
pub mod split_common_suffices;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/SharedSequenceMerger.rs"]
pub mod shared_sequence_merger;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/MergeCommonSuffices.rs"]
pub mod merge_common_suffices;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/KBestHaplotype.rs"]
pub mod k_best_haplotype;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/KBestHaplotypeFinder.rs"]
pub mod k_best_haplotype_finder;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/graphs/GraphBasedKBestHaplotypeFinder.rs"]
pub mod graph_based_k_best_haplotype_finder;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/collections/Permutation.rs"]
pub mod permutation;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/genotyper/AlleleListPermutation.rs"]
pub mod allele_list_permutation;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/genotyper/AlleleList.rs"]
pub mod allele_list;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/genotyper/IndexedAlleleList.rs"]
pub mod indexed_allele_list;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingData.rs"]
pub mod genotyping_data;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingLikelihoods.rs"]
pub mod genotyping_likelihoods;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypingModel.rs"]
pub mod genotyping_model;

#[cfg(any(feature = "htsjdk-jni",feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleLikelihoodMatrixMapper.rs"]
pub mod allele_likelihood_matrix_mapper;

#[cfg(any(feature = "jvm-free",all(feature = "htsjdk-jni", feature = "jdk-math")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/IndependentSampleGenotypesModel.rs"]
pub mod independent_sample_genotypes_model;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/DRAGENGenotypesModel.rs"]
pub mod dragen_genotypes_model;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/DRAGENGenotypesModel/native.rs"]
pub mod dragen_genotypes_model;
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeLikelihoodCalculatorDRAGEN.rs"]
pub mod genotype_likelihood_calculator_dragen;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeLikelihoodCalculatorDRAGEN/native.rs"]
pub mod genotype_likelihood_calculator_dragen;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DragstrParams.rs"]
pub mod dragstr_params;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DragstrReferenceAnalyzer.rs"]
pub mod dragstr_reference_analyzer;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/genotyper/GenotypePriorCalculator.rs"]
pub mod genotype_prior_calculator;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/dragstr/DragstrParamUtils.rs"]
pub mod dragstr_param_utils;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/DragstrVariantContextAnnotations.rs"]
pub mod dragstr_variant_context_annotations;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/DragstrReadSTRAnalyzer.rs"]
pub mod dragstr_read_str_analyzer;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/DragstrPairHMMInputScoreImputator.rs"]
pub mod dragstr_pairhmm_input_score_imputator;

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/tools/sv/SVFeaturesHeader.rs"]
pub mod sv_features_header;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SVFeature.rs"]
pub mod sv_feature;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/DepthEvidence.rs"]
pub mod depth_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/FeatureSink.rs"]
pub mod feature_sink;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/FeatureOutputCodecFinder.rs"]
pub mod feature_output_codec_finder;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/io/FeatureOutputStream.rs"]
pub mod feature_output_stream;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/io/BlockCompressedIntervalStream.rs"]
pub mod block_compressed_interval_stream;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/DepthEvidenceBCICodec.rs"]
pub mod depth_evidence_bci_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/FeatureOutputCodec.rs"]
pub mod feature_output_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/conversion/GtfInfo.rs"]
pub mod gtf_info;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/conversion/GtfToBed.rs"]
pub mod gtf_to_bed;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/FeatureWalker.rs"]
pub mod feature_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/reference/ReferenceUtils/native.rs"]
mod reference_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/PrintReadCounts.rs"]
pub mod print_read_counts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/ConvertCountsToDepthFile.rs"]
pub mod convert_counts_to_depth_file;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/CondenseDepthEvidence.rs"]
pub mod condense_depth_evidence;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/PrintDistantMates.rs"]
pub mod print_distant_mates;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/DuplicateSetWalker.rs"]
pub(crate) mod duplicate_set_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/consensus/MoleculeID.rs"]
pub(crate) mod molecule_id;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/consensus/ReadsWithSameUMI.rs"]
pub(crate) mod reads_with_same_umi;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/consensus/DownsampleByDuplicateSet.rs"]
pub(crate) mod downsample_by_duplicate_set;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/FlowBasedArgumentCollection/native.rs"]
pub(crate) mod flow_based_argument_collection_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/FlowBasedReadUtils/native.rs"]
pub(crate) mod flow_based_read_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/FlowBasedRead/native.rs"]
pub(crate) mod flow_based_read_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/AddFlowBaseQuality.rs"]
pub(crate) mod add_flow_base_quality;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/FlowFeatureMapper.rs"]
pub(crate) mod flow_feature_mapper;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/GroundTruthScorer.rs"]
pub(crate) mod ground_truth_scorer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/variant/writers/GVCFBlockCombiner/native.rs"]
pub mod gvcf_block_combiner_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/featuremapping/AddFlowSNVQuality/native.rs"]
pub(crate) mod add_flow_snv_quality_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/SeriesStats/native.rs"]
pub(crate) mod series_stats_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/ReadAnonymizer.rs"]
pub(crate) mod read_anonymizer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/LeftAlignIndels.rs"]
pub(crate) mod left_align_indels;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/ClipReads.rs"]
pub(crate) mod clip_reads;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/clipping/ClippingRepresentation.rs"]
pub(crate) mod clipping_representation;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/clipping/ClippingOp/native.rs"]
pub(crate) mod clipping_op_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/clipping/ReadClipper/native.rs"]
pub(crate) mod read_clipper_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/PrintReads/native.rs"]
pub(crate) mod print_reads_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/UnmarkDuplicates/native.rs"]
pub(crate) mod unmark_duplicates_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/AddOriginalAlignmentTags/native.rs"]
pub(crate) mod add_original_alignment_tags_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/transformers/MisencodedBaseQualityReadTransformer/native.rs"]
pub(crate) mod misencoded_base_quality_read_transformer_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/FixMisencodedBaseQualityReads/native.rs"]
pub(crate) mod fix_misencoded_base_quality_reads_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/RevertBaseQualityScores/native.rs"]
pub(crate) mod revert_base_quality_scores_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/SplitReads/native.rs"]
pub(crate) mod split_reads_native;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/GatherVcfsCloud.rs"]
pub mod gather_vcfs_cloud;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProgressLogger.rs"]
pub mod progress_logger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/logging/OneShotLogger.rs"]
pub mod one_shot_logger;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/nio/NioFileCopierWithProgressMeter.rs"]
pub mod nio_file_copier_with_progress_meter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/nio/NioFileCopierWithProgressMeterResults.rs"]
pub mod nio_file_copier_with_progress_meter_results;

#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/CRAMIssue8768Detector.rs"]
pub mod cram_issue8768_detector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/PrintFileDiagnostics/native.rs"]
pub mod print_file_diagnostics_native;
#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/filediagnostics/CRAMIssue8768Analyzer.rs"]
pub mod cram_issue8768_analyzer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/xsvLocatableTable/XsvLocatableTableCodec/native.rs"]
pub(crate) mod xsv_codec_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/AnnotatedIntervalCodec/native.rs"]
pub(crate) mod annotated_interval_codec_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/AnnotatedInterval.rs"]
pub mod region_annotated_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/AnnotatedIntervalHeader.rs"]
pub mod region_annotated_interval_header;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/AnnotatedIntervalWriter.rs"]
pub mod region_annotated_interval_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/SimpleAnnotatedIntervalWriter.rs"]
pub mod simple_annotated_interval_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/AnnotatedIntervalCollection.rs"]
pub mod region_annotated_interval_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/annotatedinterval/AnnotatedIntervalUtils.rs"]
pub mod region_annotated_interval_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/MergeAnnotatedRegions.rs"]
pub mod merge_annotated_regions;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/MergeAnnotatedRegionsByAnnotation.rs"]
pub mod merge_annotated_regions_by_annotation;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/IntervalUtils/annotated.rs"]
pub(crate) mod annotated_interval_utils_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/germlinetagging/SimpleGermlineTagger.rs"]
pub mod simple_germline_tagger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/ExomeStandardArgumentDefinitions.rs"]
pub mod exome_standard_argument_definitions;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/TagGermlineEvents.rs"]
pub mod tag_germline_events;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/utils/CombineSegmentBreakpoints.rs"]
pub mod combine_segment_breakpoints;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/CollectAllelicCounts.rs"]
pub mod collect_allelic_counts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/DenoiseReadCounts.rs"]
pub mod denoise_read_counts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/plotting/PlottingUtils.rs"]
mod plotting_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/plotting/PlotDenoisedCopyRatios.rs"]
pub mod plot_denoised_copy_ratios;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/plotting/PlotModeledSegments.rs"]
pub mod plot_modeled_segments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/denoising/GCBiasCorrector.rs"]
pub mod gc_bias_corrector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/SVD.rs"]
pub mod svd;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/SimpleSVD.rs"]
pub mod simple_svd;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/SingularValueDecomposer.rs"]
pub mod singular_value_decomposer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/ApacheSingularValueDecomposer.rs"]
pub mod apache_singular_value_decomposer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/OjAlgoSingularValueDecomposer.rs"]
pub mod oj_algo_singular_value_decomposer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/spark/SparkConverter.rs"]
pub mod spark_converter;
#[cfg(feature = "jvm-free")]
#[path = "../../../integrations/spark/row_matrix.rs"]
pub mod spark_row_matrix;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/SVDFactory.rs"]
pub mod svd_factory;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/svd/SparkSingularValueDecomposer.rs"]
pub mod spark_singular_value_decomposer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/denoising/SVDDenoisingUtils.rs"]
pub mod svd_denoising_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/denoising/SVDReadCountPanelOfNormals.rs"]
pub mod svd_read_count_panel_of_normals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/denoising/HDF5SVDReadCountPanelOfNormals.rs"]
pub mod hdf5_svd_read_count_panel_of_normals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/denoising/SVDDenoisedCopyRatioResult.rs"]
pub mod svd_denoised_copy_ratio_result;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/MatrixSummaryUtils.rs"]
pub mod matrix_summary_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/datacollection/AllelicCountCollector/native.rs"]
pub(crate) mod allelic_count_collector_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/LocusWalker/native.rs"]
pub(crate) mod locus_walker_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/LocusWalker/contexts.rs"]
pub(crate) mod locus_walker_contexts;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/IntervalAlignmentContextIterator/native.rs"]
mod interval_alignment_context_iterator_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/CallableLoci.rs"]
mod callable_loci;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/DoCOutputType.rs"]
mod doc_output_type;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/CoverageUtils.rs"]
mod coverage_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/DepthOfCoverageStats.rs"]
mod depth_of_coverage_stats;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/DepthOfCoveragePartitionedDataStore.rs"]
mod depth_of_coverage_partitioned_data_store;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/CoverageOutputWriter.rs"]
mod coverage_output_writer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/coverage/DepthOfCoverage.rs"]
mod depth_of_coverage;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/MethylationTypeCaller.rs"]
mod methylation_type_caller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/rnaseq/ASEReadCounter.rs"]
mod ase_read_counter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/MultiplePassReadWalker.rs"]
mod multiple_pass_read_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/transformers/MappingQualityReadTransformer.rs"]
mod mapping_quality_read_transformer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/transformers/NDNCigarReadTransformer.rs"]
mod ndn_cigar_read_transformer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/SATagBuilder.rs"]
mod sa_tag_builder;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/rnaseq/OverhangFixingManager.rs"]
mod overhang_fixing_manager;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/ArtificialReadUtils.rs"]
mod artificial_read_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/rnaseq/SplitNCigarReads.rs"]
mod split_n_cigar_reads;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/LocusWalkerByInterval.rs"]
mod locus_walker_by_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/ReservoirDownsampler/native.rs"]
mod reservoir_downsampler_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/IGVUtils.rs"]
pub mod igv_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/MultiIntervalLocalReadShard/native.rs"]
pub mod multi_interval_local_read_shard_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/downsampling/LevelingDownsampler/native.rs"]
mod leveling_downsampler_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/ReadStateManager/native.rs"]
mod read_state_manager_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/PerSampleReadStateManager/native.rs"]
mod per_sample_read_state_manager_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/locusiterator/SamplePartitioner/native.rs"]
mod sample_partitioner_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/qc/Pileup.rs"]
pub mod pileup;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/sampileup/SAMPileupElement.rs"]
mod sam_pileup_element;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/sampileup/SAMPileupFeature.rs"]
mod sam_pileup_feature;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/fragments/FragmentCollection/native.rs"]
mod fragment_collection_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/pileup/ReadPileup/native.rs"]
mod read_pileup_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/qc/CheckPileup.rs"]
mod check_pileup;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadUtils/native.rs"]
pub(crate) mod read_utils_native;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/CreateHadoopBamSplittingIndex.rs"]
pub mod create_hadoop_bam_splitting_index;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/spark/SparkUtils.rs"]
pub mod spark_utils;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/ConvertHeaderlessHadoopBamShardToBam.rs"]
pub mod convert_headerless_hadoop_bam_shard_to_bam;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/DbSnpBitSetUtil.rs"]
pub mod db_snp_bit_set_util;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/DbSnpVariantType.rs"]
pub mod db_snp_variant_type;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVariant.rs"]
pub mod gatk_variant;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/MinimalVariant.rs"]
pub mod minimal_variant;
#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/variant/VariantContextVariantAdapter.rs"]
pub mod variant_context_variant_adapter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/CollectAllelicCountsSpark.rs"]
pub mod collect_allelic_counts_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/LocusWalkerSpark.rs"]
pub(crate) mod locus_walker_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/CreateReadCountPanelOfNormals.rs"]
pub mod create_read_count_panel_of_normals;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SparkCommandLineArgumentCollection.rs"]
pub(crate) mod spark_command_line_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SparkContextFactory.rs"]
pub mod spark_context_factory;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/GATKRegistrator.rs"]
pub mod gatk_registrator;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/ParallelCopyGCSDirectoryIntoHDFSSpark.rs"]
pub mod parallel_copy_gcs_directory_into_hdfs_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SparkCommandLineProgram.rs"]
pub(crate) mod spark_command_line_program;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/GATKSparkTool.rs"]
pub(crate) mod gatk_spark_tool;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReadsSparkSource.rs"]
pub(crate) mod reads_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/reference/ReferenceBases/native.rs"]
pub mod utils_reference_bases_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceSparkSource.rs"]
pub mod reference_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceFileSparkSource.rs"]
pub mod reference_file_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/reference/TwoBitReference.rs"]
pub mod two_bit_reference;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceTwoBitSparkSource.rs"]
pub mod reference_two_bit_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceWindowFunctions.rs"]
pub mod reference_window_functions;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceHadoopSparkSource.rs"]
pub mod reference_hadoop_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReferenceMultiSparkSource.rs"]
pub mod reference_multi_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/VariantsSparkSource.rs"]
pub(crate) mod variants_spark_source;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/CountReadsSpark.rs"]
pub(crate) mod count_reads_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/CountBasesSpark.rs"]
pub(crate) mod count_bases_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/CountVariantsSpark.rs"]
pub(crate) mod count_variants_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/FlagStatSpark.rs"]
pub(crate) mod flag_stat_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MetricsArgumentCollection.rs"]
pub(crate) mod metrics_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MetricsUtils.rs"]
pub(crate) mod metrics_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/QualityYieldMetrics.rs"]
pub(crate) mod quality_yield_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/QualityYieldMetricsArgumentCollection.rs"]
pub(crate) mod quality_yield_metrics_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/MetricsCollectorSpark.rs"]
pub(crate) mod metrics_collector_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/MetricsCollectorSparkTool.rs"]
pub(crate) mod metrics_collector_spark_tool;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/QualityYieldMetricsCollectorSpark.rs"]
pub(crate) mod quality_yield_metrics_collector_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/CollectQualityYieldMetricsSpark.rs"]
pub(crate) mod collect_quality_yield_metrics_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/analysis/BaseDistributionByCycleMetrics.rs"]
pub(crate) mod base_distribution_by_cycle_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/QualityScoreDistributionSpark.rs"]
pub(crate) mod quality_score_distribution_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/MeanQualityByCycleSpark.rs"]
pub(crate) mod mean_quality_by_cycle_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/CollectBaseDistributionByCycleSpark.rs"]
pub(crate) mod collect_base_distribution_by_cycle_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/MetricAccumulationLevelArgumentCollection.rs"]
pub(crate) mod metric_accumulation_level_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MetricAccumulationLevel.rs"]
pub mod metric_accumulation_level;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/PerUnitMetricCollector.rs"]
pub mod per_unit_metric_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MultiLevelMetrics.rs"]
pub mod multi_level_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MultiLevelCollector.rs"]
pub mod multi_level_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/SAMRecordAndReference.rs"]
pub mod sam_record_and_reference;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/SAMRecordMultiLevelCollector.rs"]
pub mod sam_record_multi_level_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/SAMRecordAndReferenceMultiLevelCollector.rs"]
pub mod sam_record_and_reference_multi_level_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/MultiLevelReducibleCollector.rs"]
pub(crate) mod multi_level_reducible_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/InsertSizeMetrics.rs"]
pub(crate) mod insert_size_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/InsertSizeMetricsArgumentCollection.rs"]
pub(crate) mod insert_size_metrics_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/InsertSizeMetricsCollectorArgs.rs"]
pub(crate) mod insert_size_metrics_collector_args;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/PerUnitInsertSizeMetricsCollector.rs"]
pub(crate) mod per_unit_insert_size_metrics_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/metrics/InsertSizeMetricsCollector.rs"]
pub(crate) mod insert_size_metrics_collector;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/InsertSizeMetricsCollectorSpark.rs"]
pub(crate) mod insert_size_metrics_collector_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/CollectInsertSizeMetricsSpark.rs"]
pub(crate) mod collect_insert_size_metrics_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/metrics/CollectMultipleMetricsSpark.rs"]
pub(crate) mod collect_multiple_metrics_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/LocusWalkerContext.rs"]
pub(crate) mod locus_walker_context;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ShardBoundary.rs"]
pub mod shard_boundary;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/Shard.rs"]
pub mod shard;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ShardBoundaryShard.rs"]
pub mod shard_boundary_shard;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/MultiIntervalShard.rs"]
pub mod multi_interval_shard;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ShardToMultiIntervalShardAdapter.rs"]
pub mod shard_to_multi_interval_shard_adapter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceShard.rs"]
pub mod reference_shard;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/VariantShard.rs"]
pub mod variant_shard;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/RangePartitionCoalescer.rs"]
pub(crate) mod range_partition_coalescer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SparkSharder.rs"]
pub(crate) mod spark_sharder;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/VariantWalkerSpark.rs"]
pub(crate) mod variant_walker_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/VariantWalkerContext.rs"]
pub(crate) mod variant_walker_context;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/VariantsSparkSink.rs"]
pub(crate) mod variants_spark_sink;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/PrintVariantsSpark.rs"]
pub(crate) mod print_variants_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/NonChecksumLocalFileSystem.rs"]
pub mod non_checksum_local_file_system;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/datasources/ReadsSparkSink.rs"]
pub(crate) mod reads_spark_sink;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/PrintReadsSpark.rs"]
pub(crate) mod print_reads_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/SortSamSpark.rs"]
pub(crate) mod sort_sam_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/RevertSamSpark.rs"]
pub(crate) mod revert_sam_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/transforms/markduplicates/MarkDuplicatesSparkUtils.rs"]
pub(crate) mod mark_duplicates_spark_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/transforms/markduplicates/MarkDuplicatesSpark.rs"]
pub(crate) mod mark_duplicates_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/ExtractOriginalAlignmentRecordsByNameSpark.rs"]
pub(crate) mod extract_original_alignment_records_by_name_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/ReadMetadata.rs"]
pub(crate) mod sv_read_metadata;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/AlignedAssemblyOrExcuse.rs"]
pub mod sv_aligned_assembly_or_excuse;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/InsertSizeDistributionShape.rs"]
pub mod insert_size_distribution_shape;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/InsertSizeDistribution.rs"]
pub mod insert_size_distribution;
#[cfg(feature = "jvm-free")]
#[path = "htsjdk/samtools/SAMRecordSparkCodec.rs"]
pub mod sam_record_spark_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SAMRecordSerializer.rs"]
pub mod sam_record_serializer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/spark/SAMRecordToGATKReadAdapterSerializer.rs"]
pub mod sam_record_to_gatk_read_adapter_serializer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/LibraryStatistics.rs"]
pub(crate) mod sv_library_statistics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/SVReadFilter.rs"]
pub(crate) mod sv_read_filter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/StructuralVariationDiscoveryArgumentCollection.rs"]
pub(crate) mod structural_variation_discovery_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/IntHistogram.rs"]
pub(crate) mod spark_int_histogram;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/SVInterval.rs"]
pub mod sv_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVLocation.rs"]
pub mod sv_location;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVFileUtils.rs"]
pub mod sv_file_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/SVIntervalTree.rs"]
pub(crate) mod sv_interval_tree;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/TextMDCodec.rs"]
pub(crate) mod text_md_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/FlatMapGluer.rs"]
pub(crate) mod flat_map_gluer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/PileupSpark.rs"]
pub(crate) mod pileup_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/validation/CompareDuplicatesSpark.rs"]
pub(crate) mod compare_duplicates_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/CalcMetadataSpark.rs"]
pub(crate) mod calc_metadata_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/ExtractSVEvidenceSpark.rs"]
pub(crate) mod extract_sv_evidence_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/FindBreakpointEvidenceSpark.rs"]
pub mod find_breakpoint_evidence_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/ComplexityPartitioner.rs"]
pub mod complexity_partitioner;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/IntervalCoverageFinder.rs"]
pub(crate) mod sv_interval_coverage_finder;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/ReadClassifier.rs"]
pub(crate) mod sv_read_classifier;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/BreakpointEvidence.rs"]
pub mod sv_breakpoint_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/StrandedInterval.rs"]
pub mod stranded_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/PairedStrandedIntervals.rs"]
pub mod paired_stranded_intervals;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/PairedStrandedIntervalTree.rs"]
pub mod paired_stranded_interval_tree;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/PartitionCrossingChecker.rs"]
pub mod partition_crossing_checker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/BreakpointEvidenceClusterer.rs"]
pub mod breakpoint_evidence_clusterer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/BreakpointDensityFilter.rs"]
pub mod breakpoint_density_filter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/EvidenceTargetLink.rs"]
pub mod evidence_target_link;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/EvidenceTargetLinkClusterer.rs"]
pub mod evidence_target_link_clusterer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/TemplateFragmentOrdinal.rs"]
pub(crate) mod template_fragment_ordinal;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/Strand.rs"]
pub mod sv_strand;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AlignmentInterval.rs"]
pub mod sv_alignment_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/ContigAlignmentsModifier.rs"]
pub mod sv_contig_alignments_modifier;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AlignedContigGenerator.rs"]
pub mod sv_aligned_contig_generator;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AssemblyContigAlignmentsRDDProcessor.rs"]
pub mod sv_assembly_contig_alignments_rdd_processor;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/StrandSwitch.rs"]
pub mod sv_strand_switch;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AssemblyContigWithFineTunedAlignments.rs"]
pub mod sv_fine_tuned_alignments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/TypeInferredFromSimpleChimera.rs"]
pub mod sv_inferred_type;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/SimpleChimera.rs"]
pub mod sv_simple_chimera;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AlignedContig.rs"]
pub mod sv_aligned_contig;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/ContigChimericAlignmentIterativeInterpreter.rs"]
pub mod sv_contig_chimeric_alignment_interpreter;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/SimpleNovelAdjacencyAndChimericAlignmentEvidence.rs"]
pub mod sv_chimeric_alignment_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVFastqUtils.rs"]
pub mod sv_fastq_utils;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/KSWindowFinder.rs"]
pub(crate) mod ks_window_finder;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/MarkDuplicatesSparkArgumentCollection.rs"]
pub(crate) mod mark_duplicates_spark_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OpticalDuplicatesArgumentCollection.rs"]
pub(crate) mod optical_duplicates_arguments;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/markduplicates/MarkDuplicatesScoringStrategy.rs"]
pub(crate) mod mark_duplicates_scoring_strategy;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/markduplicates/GATKDuplicationMetrics.rs"]
pub(crate) mod gatk_duplication_metrics;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/markduplicates/LibraryIdGenerator.rs"]
pub(crate) mod library_id_generator;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/markduplicates/sparkrecords/MarkDuplicatesSparkRecord.rs"]
pub mod mark_duplicates_spark_record;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/markduplicates/ReadsKey.rs"]
pub(crate) mod reads_key;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadCoordinateComparator/native.rs"]
pub(crate) mod read_coordinate_comparator_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/ReadsWriteFormat.rs"]
pub(crate) mod reads_write_format;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/HeaderlessSAMRecordCoordinateComparator.rs"]
pub(crate) mod headerless_sam_record_coordinate_comparator;

#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/SplitCRAM/native.rs"]
pub mod split_cram_native;

#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/DumpTabixIndex/native.rs"]
pub mod dump_tabix_index_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/PileupSummary/native.rs"]
pub(crate) mod pileup_summary_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/GetPileupSummaries/native.rs"]
pub mod get_pileup_summaries_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/GatherPileupSummaries/native.rs"]
pub mod gather_pileup_summaries_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/CalculateContamination/native.rs"]
pub mod calculate_contamination_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationModel/native.rs"]
pub(crate) mod contamination_model_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationSegmenter/native.rs"]
pub(crate) mod contamination_segmenter_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationRecord/native.rs"]
pub(crate) mod contamination_record_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/contamination/MinorAlleleFractionRecord/native.rs"]
pub(crate) mod minor_allele_fraction_record_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/NormalArtifactRecord/native.rs"]
pub(crate) mod normal_artifact_record_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/GetNormalArtifactData/native.rs"]
pub mod get_normal_artifact_data_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/GatherNormalArtifactData/native.rs"]
pub mod gather_normal_artifact_data_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/MutectStats/native.rs"]
pub(crate) mod mutect_stats_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/MergeMutectStats/native.rs"]
pub mod merge_mutect_stats_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/ShiftFasta/native.rs"]
pub mod shift_fasta_native;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableReader/native.rs"]
pub(crate) mod table_reader_native;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/MultiFeatureWalker.rs"]
mod multi_feature_walker;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/DepthEvidenceSortMerger.rs"]
mod depth_evidence_sort_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/PrintSVEvidence.rs"]
mod print_sv_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/AbstractEvidenceSortMerger.rs"]
mod abstract_evidence_sort_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SplitReadEvidence.rs"]
mod split_read_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/SplitReadEvidenceBCICodec.rs"]
mod split_read_evidence_bci_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SplitReadEvidenceSortMerger.rs"]
mod split_read_evidence_sort_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SiteDepth.rs"]
mod site_depth;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/SiteDepthBCICodec.rs"]
mod site_depth_bci_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SiteDepthSortMerger.rs"]
mod site_depth_sort_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/DiscordantPairEvidence.rs"]
mod discordant_pair_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/DiscordantPairEvidenceBCICodec.rs"]
mod discordant_pair_evidence_bci_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/BafEvidence.rs"]
mod baf_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/codecs/BafEvidenceBCICodec.rs"]
mod baf_evidence_bci_codec;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/BafEvidenceSortMerger.rs"]
mod baf_evidence_sort_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/sv/CollectSVEvidence.rs"]
mod collect_sv_evidence;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/sv/SiteDepthtoBAF.rs"]
mod site_depth_to_baf;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/rnaseq/GeneExpressionEvaluation.rs"]
mod gene_expression_evaluation;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/AllelePileupCounter.rs"]
pub mod allele_pileup_counter;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/PowerCalculationUtils.rs"]
pub mod power_calculation_utils;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/BasicValidationResult.rs"]
pub mod basic_validation_result;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/BasicSomaticShortMutationValidator.rs"]
pub mod basic_somatic_short_mutation_validator;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/validation/basicshortmutpileup/ValidateBasicSomaticShortMutations.rs"]
pub mod validate_basic_somatic_short_mutations;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/data/VariantType.rs"]
mod vqsr_variant_type;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/data/LabeledVariantAnnotationsDatum.rs"]
mod labeled_variant_annotations_datum;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/data/LabeledVariantAnnotationsData.rs"]
mod labeled_variant_annotations_data;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/LabeledVariantAnnotationsWalker.rs"]
mod labeled_variant_annotations_walker;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/scalable/ExtractVariantAnnotations.rs"]
pub mod extract_variant_annotations;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantDataManager.rs"]
mod variant_data_manager;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantRecalibrationUtils.rs"]
mod variant_recalibration_utils;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/ApplyVQSR.rs"]
pub mod apply_vqsr;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantDatum.rs"]
mod variant_datum;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/TrainingSet.rs"]
mod training_set;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/MultivariateGaussian.rs"]
mod multivariate_gaussian;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/GaussianMixtureModel.rs"]
mod gaussian_mixture_model;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantRecalibratorEngine.rs"]
mod variant_recalibrator_engine;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/TrancheManager.rs"]
mod tranche_manager;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/vqsr/VariantRecalibrator.rs"]
pub mod variant_recalibrator;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/MultiVariantWalkerGroupedByOverlap.rs"]
pub mod multi_variant_walker_grouped_by_overlap;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/VCFComparator.rs"]
pub mod vcf_comparator;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/PalindromeArtifactClipReadTransformer.rs"]
pub mod palindrome_artifact_clip_read_transformer;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/Mutect2.rs"]
pub mod mutect2;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/FeaturizedReadSets.rs"]
pub mod featurized_read_sets;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/annotator/AssemblyComplexity.rs"]
pub mod assembly_complexity;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/mutect/PermutectDatasetEngine.rs"]
pub mod permutect_dataset_engine;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PileupDetectionArgumentCollection.rs"]
pub mod pileup_detection_argument_collection;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pileup/PileupBasedAlleles.rs"]
pub mod pileup_based_alleles;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AlleleFilteringMutect.rs"]
pub mod allele_filtering_mutect;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/readthreading/ReadThreadingAssembler/native.rs"]
pub mod read_threading_assembler_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/MutectReadThreadingAssemblerArgumentCollection.rs"]
pub mod mutect_read_threading_assembler_argument_collection;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/Fragment.rs"]
pub mod fragment;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/genotyper/AlleleLikelihoods/native.rs"]
pub mod allele_likelihoods_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/PartiallyDeterminedHaplotype.rs"]
pub mod partially_determined_haplotype;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PartiallyDeterminedHaplotypeComputationEngine.rs"]
pub mod partially_determined_haplotype_computation_engine;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/SmallBitSet.rs"]
pub mod small_bit_set;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PairHMMModel/native.rs"]
pub mod pairhmm_model_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/N2MemoryPDPairHMM.rs"]
pub mod n2_memory_pd_pairhmm;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/LoglessPDPairHMM.rs"]
pub mod logless_pd_pairhmm;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PDPairHMM/native.rs"]
pub mod pd_pairhmm_native;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
#[path = "org/broadinstitute/hellbender/utils/variant/GATKVariantContextUtils/tandem.rs"]
pub(crate) mod tandem_utils;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PDPairHMMLikelihoodCalculationEngine.rs"]
pub mod pd_pairhmm_likelihood_calculation_engine;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/N2MemoryPairHMM.rs"]
pub mod n2_memory_pairhmm;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/LoglessPairHMM/native.rs"]
pub mod logless_pairhmm_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/ReadLikelihoodCalculationEngine/native.rs"]
pub mod read_likelihood_calculation_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/PairHMM/native.rs"]
pub mod pairhmm_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/PairHMMLikelihoodCalculationEngine/native.rs"]
pub mod pairhmm_likelihood_calculation_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/haplotype/FlowBasedHaplotype/native.rs"]
pub(crate) mod flow_based_haplotype_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedAlignmentArgumentCollection/native.rs"]
pub(crate) mod flow_based_alignment_argument_collection_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedAlignmentLikelihoodEngine/native.rs"]
pub(crate) mod flow_based_alignment_likelihood_engine_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/FlowBasedPairHMM/native.rs"]
pub(crate) mod flow_based_pair_hmm_native;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/FlowBasedHMMEngine/native.rs"]
pub(crate) mod flow_based_hmm_engine_native;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/LongHomopolymerHaplotypeCollapsingEngine/native.rs"]
pub(crate) mod long_homopolymer_haplotype_collapsing_engine_native;
// The per-sample likelihood filters are shared by both builds.
#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[path = "org/broadinstitute/hellbender/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingDebugger.rs"]
pub mod haplotype_caller_genotyping_debugger;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/VectorLoglessPairPDHMM.rs"]
pub mod vector_logless_pair_pdhmm;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/VectorLoglessPairHMM/native.rs"]
pub mod vector_logless_pairhmm_native;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/ReadTransformer.rs"]
pub mod read_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/BaseQualityReadTransformer.rs"]
pub mod base_quality_read_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/BaseQualityClipReadTransformer.rs"]
pub mod base_quality_clip_read_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/StripMateNumberTransformer.rs"]
pub mod strip_mate_number_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/AdapterTrimTransformer.rs"]
pub mod adapter_trim_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/SimpleRepeatMaskTransformer.rs"]
pub mod simple_repeat_mask_transformer;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/illumina/AdapterPair.rs"]
pub mod adapter_pair;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/illumina/IlluminaAdapterPair.rs"]
pub mod illumina_adapter_pair;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/ReadTransformerSparkifier.rs"]
pub mod read_transformer_sparkifier;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/ReadFilterSparkifier.rs"]
pub mod read_filter_sparkifier;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/engine/PartialReadWalker.rs"]
pub mod partial_read_walker;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/iterators/CloseAtEndIterator.rs"]
pub mod close_at_end_iterator;

#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/HitsForInsert.rs"]
pub mod hits_for_insert;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/PrimaryAlignmentSelectionStrategy.rs"]
pub mod primary_alignment_selection_strategy;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/BestMapqPrimaryAlignmentSelectionStrategy.rs"]
pub mod best_mapq_primary_alignment_selection_strategy;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/BestEndMapqPrimaryAlignmentStrategy.rs"]
pub mod best_end_mapq_primary_alignment_strategy;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/EarliestFragmentPrimaryAlignmentSelectionStrategy.rs"]
pub mod earliest_fragment_primary_alignment_selection_strategy;
#[cfg(all(feature = "jvm-free",not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/MostDistantPrimaryAlignmentSelectionStrategy.rs"]
pub mod most_distant_primary_alignment_selection_strategy;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/MultiHitAlignedReadIterator.rs"]
pub mod multi_hit_aligned_read_iterator;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/AbstractAlignmentMerger.rs"]
pub mod abstract_alignment_merger;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/read/mergealignment/SamAlignmentMerger.rs"]
pub mod sam_alignment_merger;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/StreamLocation.rs"]
pub mod stream_location;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/InputStreamSettings.rs"]
pub mod input_stream_settings;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/OutputStreamSettings.rs"]
pub mod output_stream_settings;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProcessSettings.rs"]
pub mod process_settings;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ScriptExecutorException.rs"]
pub mod script_executor_exception;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/python/PythonScriptExecutorException.rs"]
pub mod python_script_executor_exception;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProcessControllerBase.rs"]
pub mod process_controller_base;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProcessController.rs"]
pub mod process_controller;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantrecalling/HaplotypeBasedVariantRecallerArgumentCollection.rs"]
pub mod haplotype_based_variant_recaller_argument_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/variantrecalling/HaplotypeRegionWalker.rs"]
pub mod haplotype_region_walker;
#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/walkers/variantrecalling/TrimmedReadsReader.rs"]
pub mod trimmed_reads_reader;
#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/walkers/variantrecalling/VariantRecallerResultWriter.rs"]
pub mod variant_recaller_result_writer;
#[cfg(feature="jvm-free")]
#[path="org/broadinstitute/hellbender/tools/walkers/variantrecalling/HaplotypeBasedVariantRecaller.rs"]
pub mod haplotype_based_variant_recaller;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/Log10PairHMM/native.rs"]
pub mod log10_pairhmm_native;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/bwa/BwaArgumentCollection.rs"]
pub mod bwa_argument_collection;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/bwa/BwaSparkEngine.rs"]
pub mod bwa_spark_engine;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/bwa/BwaSpark.rs"]
pub mod bwa_spark;
#[cfg(all(feature = "gkl-bgzf", feature = "bwa-index", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/ReadsPipelineSpark.rs"]
pub mod reads_pipeline_spark;
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/HaplotypeCallerSpark.rs"]
pub mod haplotype_caller_spark;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/pipelines/BwaAndMarkDuplicatesPipelineSpark.rs"]
pub mod bwa_and_mark_duplicates_pipeline_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/gcnv/IntegerCopyNumberState.rs"]
pub mod integer_copy_number_state;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/LinearCopyRatio.rs"]
pub mod linear_copy_ratio;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/LinearCopyRatioCollection.rs"]
pub mod linear_copy_ratio_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/NonLocatableDoubleCollection.rs"]
pub mod non_locatable_double_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/BaselineCopyNumberCollection.rs"]
pub mod baseline_copy_number_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/gcnv/GermlineCNVNamingConstants.rs"]
pub mod germline_cnv_naming_constants;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/CopyNumberPosteriorDistribution.rs"]
pub mod copy_number_posterior_distribution;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/IntervalCopyNumberGenotypingData.rs"]
pub mod interval_copy_number_genotyping_data;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/CopyNumberPosteriorDistributionCollection.rs"]
pub mod copy_number_posterior_distribution_collection;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/gcnv/GermlineCNVVariantComposer.rs"]
pub mod germline_cnv_variant_composer;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/gcnv/GermlineCNVIntervalVariantComposer.rs"]
pub mod germline_cnv_interval_variant_composer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/records/IntegerCopyNumberSegment.rs"]
pub mod integer_copy_number_segment;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/IntegerCopyNumberSegmentCollection.rs"]
pub mod integer_copy_number_segment_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/formats/collections/OverlappingIntegerCopyNumberSegmentCollection.rs"]
pub mod overlapping_integer_copy_number_segment_collection;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/gcnv/GermlineCNVSegmentVariantComposer.rs"]
pub mod germline_cnv_segment_variant_composer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/copynumber/PostprocessGermlineCNVCalls.rs"]
pub mod postprocess_germline_cnv_calls;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/logging/BunnyLog.rs"]
pub mod bunny_log;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/CapturedStreamOutputSnapshot.rs"]
pub mod captured_stream_output_snapshot;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/ProcessControllerAckResult.rs"]
pub mod process_controller_ack_result;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/StreamingToolConstants.rs"]
pub mod streaming_tool_constants;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/StreamingProcessController.rs"]
pub mod streaming_process_controller;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/python/StreamingPythonScriptExecutor.rs"]
pub mod streaming_python_script_executor;

#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalFeatureInputArgumentCollection.rs"]
pub mod optional_feature_input_argument_collection;

#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalVariantInputArgumentCollection.rs"]
pub mod optional_variant_input_argument_collection;

#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredFeatureInputArgumentCollection.rs"]
pub mod required_feature_input_argument_collection;

#[cfg(feature = "native-import-cli")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/RequiredVariantInputArgumentCollection.rs"]
pub mod required_variant_input_argument_collection;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/transformers/DUSTReadTransformer.rs"]
pub mod dust_read_transformer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetClass.rs"]
pub mod htsget_class;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetFormat.rs"]
pub mod htsget_format;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetRequestBuilder.rs"]
pub mod htsget_request_builder;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetRequestField.rs"]
pub mod htsget_request_field;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/HttpUtils.rs"]
pub mod http_utils;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetResponse.rs"]
pub mod htsget_response;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/htsgetreader/HtsgetErrorResponse.rs"]
pub mod htsget_error_response;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/HtsgetReader.rs"]
pub mod htsget_reader;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/UniqueIDWrapper.rs"]
pub mod unique_id_wrapper;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/UnsignedTypeUtil.rs"]
pub mod unsigned_type_util;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/tsv/SimpleXSVWriter.rs"]
pub mod simple_xsv_writer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/ReadContextData.rs"]
pub mod read_context_data;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/AutoCloseableReference.rs"]
pub mod auto_closeable_reference;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/LargeLongHopscotchSet.rs"]
pub mod large_long_hopscotch_set;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/LongHopscotchSet.rs"]
pub mod long_hopscotch_set;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/LongBloomFilter.rs"]
pub mod long_bloom_filter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/LongIterator.rs"]
pub mod long_iterator;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/iterators/AllLocusIterator.rs"]
pub mod all_locus_iterator;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/read/PrimaryAlignmentKey.rs"]
pub mod primary_alignment_key;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/runtime/AsynchronousStreamWriter.rs"]
pub mod asynchronous_stream_writer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/SetSizeUtils.rs"]
pub mod set_size_utils;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/cmdline/programgroups/ExampleProgramGroup.rs"]
pub mod example_program_group;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/AdaptiveMetropolisSampler.rs"]
pub mod adaptive_metropolis_sampler;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/mcmc/ParameterTableColumn.rs"]
pub mod parameter_table_column;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/alignment/AlignedAssembly.rs"]
pub mod sv_aligned_assembly;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/WalkerBase.rs"]
pub mod walker_base;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/engine/IntervalWalker.rs"]
pub mod interval_walker;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/HopscotchCollection.rs"]
pub mod hopscotch_collection;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/HopscotchSet.rs"]
pub mod hopscotch_set;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/PairWalker.rs"]
pub mod pair_walker;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "org/broadinstitute/hellbender/tools/LocalAssembler.rs"]
pub mod local_assembler;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/HopscotchUniqueMultiMapSpark.rs"]
pub mod hopscotch_unique_multi_map_spark;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/QNameAndInterval.rs"]
pub mod qname_and_interval;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/QNameFinder.rs"]
pub mod qname_finder;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/ReadsForQNamesFinder.rs"]
pub mod reads_for_qnames_finder;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/HopscotchCollectionSpark.rs"]
pub mod hopscotch_collection_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/HopscotchMapSpark.rs"]
pub mod hopscotch_map_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/HopscotchMultiMapSpark.rs"]
pub mod hopscotch_multi_map_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/utils/HopscotchSetSpark.rs"]
pub mod hopscotch_set_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/KmerCounter.rs"]
pub mod sv_kmer_counter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/QNameKmerizer.rs"]
pub mod qname_kmerizer;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/HopscotchMap.rs"]
pub mod hopscotch_map;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/HopscotchMultiMap.rs"]
pub mod hopscotch_multi_map;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/collections/HopscotchUniqueMultiMap.rs"]
pub mod hopscotch_unique_multi_map;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/QNameIntervalFinder.rs"]
pub mod qname_interval_finder;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/QNamesForKmersFinder.rs"]
pub mod qnames_for_kmers_finder;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/KmerCleaner.rs"]
pub mod kmer_cleaner;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SVReferenceUtils.rs"]
pub mod sv_reference_utils;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/evidence/FindBadGenomicKmersSpark.rs"]
pub mod find_bad_genomic_kmers_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/BreakEndVariantType.rs"]
pub mod sv_break_end_variant_type;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/SvDiscoverFromLocalAssemblyContigAlignmentsSpark.rs"]
pub mod sv_discover_from_local_assembly_contig_alignments_spark;
#[cfg(feature = "gkl-bgzf")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/CpxVariantReInterpreterSpark.rs"]
pub mod cpx_variant_re_interpreter_spark;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/BreakpointComplications.rs"]
pub mod sv_breakpoint_complications;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/BreakpointsInference.rs"]
pub mod sv_breakpoints_inference;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/CpxVariantCanonicalRepresentation.rs"]
pub mod sv_cpx_variant_canonical_representation;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/CpxVariantInducingAssemblyContig.rs"]
pub mod sv_cpx_variant_inducing_assembly_contig;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/CpxVariantInterpreter.rs"]
pub mod sv_cpx_variant_interpreter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/CpxVariantType.rs"]
pub mod sv_cpx_variant_type;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/NovelAdjacencyAndAltHaplotype.rs"]
pub mod sv_novel_adjacency;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/SegmentedCpxVariantSimpleVariantExtractor.rs"]
pub mod sv_segmented_cpx_variant_simple_variant_extractor;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/discovery/inference/SimpleNovelAdjacencyInterpreter.rs"]
pub mod sv_simple_novel_adjacency_interpreter;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/AncestralContigLocationTranslator.rs"]
pub mod ancestral_contig_location_translator;

#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/SingleFileLocationTranslator.rs"]
pub mod single_file_location_translator;

#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/LocationTranslationException.rs"]
pub mod location_translation_exception;

#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/walkers/groundtruth/GroundTruthReadsBuilder.rs"]
pub mod ground_truth_reads_builder;

#[cfg(feature = "native-genotypes")]
#[path = "org/broadinstitute/hellbender/utils/KV.rs"]
pub mod kv;

#[path = "org/broadinstitute/hellbender/utils/SerializableConsumer.rs"]
pub mod serializable_consumer;

#[path = "org/broadinstitute/hellbender/utils/SerializableFunction.rs"]
pub mod serializable_function;

#[path = "org/broadinstitute/hellbender/utils/SerializablePredicate.rs"]
pub mod serializable_predicate;

#[path = "org/broadinstitute/hellbender/utils/SerializableSupplier.rs"]
pub mod serializable_supplier;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/ExternalCommandlineProgramModule.rs"]
pub mod external_commandline_program_module;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
#[path = "org/broadinstitute/hellbender/tools/spark/sv/utils/SingleSequenceReferenceAligner.rs"]
pub mod sv_single_sequence_reference_aligner;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/R/RScriptLibrary.rs"]
pub mod r_script_library;
#[cfg(feature = "jvm-free")]
#[path = "org/broadinstitute/hellbender/utils/NativeUtils.rs"]
pub mod native_utils;
