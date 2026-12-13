//! Native implementations mapped to the matching GATK source package paths.
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.rs"]
pub mod allele_subsetting_utils;
#[path = "org/broadinstitute/hellbender/utils/BaseUtils.rs"]
pub mod base_utils;
#[path = "org/broadinstitute/hellbender/tools/CountBases.rs"]
pub mod count_bases;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/CountBasesInReference.rs"]
pub mod count_bases_in_reference;
#[path = "org/broadinstitute/hellbender/tools/CountReads.rs"]
pub mod count_reads;
#[path = "org/broadinstitute/hellbender/tools/walkers/CountVariants.rs"]
pub mod count_variants;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaAlternateReferenceMaker.rs"]
pub mod fasta_alternate_reference_maker;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaReferenceMaker.rs"]
pub mod fasta_reference_maker;
#[path = "org/broadinstitute/hellbender/tools/FlagStat.rs"]
pub mod flag_stat;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeAlleleCounts.rs"]
pub mod genotype_allele_counts;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeIndexCalculator.rs"]
pub mod genotype_index_calculator;
#[cfg(feature = "jdk-math")]
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeLikelihoodCalculator.rs"]
pub mod genotype_likelihood_calculator;
#[path = "bridge/genotype_math.rs"]
mod genotype_math;
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypesCache.rs"]
pub mod genotypes_cache;
#[path = "org/broadinstitute/hellbender/tools/GetSampleName.rs"]
pub mod get_sample_name;
#[path = "bridge/htsjdk_io.rs"]
mod htsjdk_io;
#[path = "org/broadinstitute/hellbender/utils/IntervalUtils.rs"]
pub mod interval_utils;
#[path = "org/broadinstitute/hellbender/utils/io/IOUtils.rs"]
mod io_utils;
#[cfg(feature = "jdk-math")]
#[path = "org/broadinstitute/hellbender/utils/genotyper/LikelihoodMatrix.rs"]
pub mod likelihood_matrix;
#[cfg(feature = "jdk-math")]
#[path = "org/broadinstitute/hellbender/utils/pairhmm/Log10PairHMM.rs"]
pub mod pairhmm;
#[path = "org/broadinstitute/hellbender/engine/ReadWalker.rs"]
mod read_walker;
#[path = "org/broadinstitute/hellbender/tools/walkers/ReferenceConfidenceVariantContextMerger.rs"]
pub mod reference_confidence_variant_context_merger;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/ReferenceWalker.rs"]
mod reference_walker;
#[path = "org/broadinstitute/hellbender/utils/SimpleInterval.rs"]
pub mod simple_interval;
#[path = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner.rs"]
pub mod smith_waterman;
#[path = "org/broadinstitute/hellbender/engine/VariantWalker.rs"]
mod variant_walker;
#[path = "org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable.rs"]
pub mod variants_to_table;
#[path = "org/broadinstitute/hellbender/engine/filters/WellformedReadFilter.rs"]
mod wellformed_read_filter;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/GenomeLoc.rs"]
mod genome_loc;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/GenomeLocParser.rs"]
mod genome_loc_parser;

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/cmdline/argumentcollections/OptionalTextOutputArgumentCollection.rs"]
mod optional_text_output;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/fasta/CachingIndexedFastaSequenceFile.rs"]
mod cached_reference;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/reference_types.rs"]
mod reference_types;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureDataSource.rs"]
mod feature_data_source;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureIntervalIterator.rs"]
mod feature_interval_iterator;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/IndexUtils.rs"]
mod index_utils;
