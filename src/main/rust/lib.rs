//! Native implementations mapped to the matching GATK source package paths.
#[path = "org/broadinstitute/hellbender/tools/walkers/genotyper/AlleleSubsettingUtils.rs"]
pub mod allele_subsetting_utils;
#[path = "org/broadinstitute/hellbender/utils/BaseUtils.rs"]
pub mod base_utils;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/CountBases.rs"]
pub mod count_bases;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/CountBasesInReference.rs"]
pub mod count_bases_in_reference;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/tools/CountReads.rs"]
pub mod count_reads;
#[path = "org/broadinstitute/hellbender/tools/walkers/CountVariants.rs"]
pub mod count_variants;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaAlternateReferenceMaker.rs"]
pub mod fasta_alternate_reference_maker;
#[path = "org/broadinstitute/hellbender/tools/walkers/fasta/FastaReferenceMaker.rs"]
pub mod fasta_reference_maker;
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
#[cfg(not(feature = "htsjdk-jni"))]
macro_rules! read_entry {
    ($module:ident, $tool:literal) => {
        pub mod $module {
            pub fn run(args: &[String]) -> Result<(), String> {
                crate::htsjdk_io::external_read_tool($tool, args)
            }
        }
    };
}
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(count_bases, "CountBases");
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(count_reads, "CountReads");
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(flag_stat, "FlagStat");
#[cfg(not(feature = "htsjdk-jni"))]
read_entry!(get_sample_name, "GetSampleName");

/// Process exit codes for the four read commands, including GATK user and runtime errors.
pub fn run_read_cli(tool: &str, args: &[String]) -> std::process::ExitCode {
    #[cfg(feature = "htsjdk-jni")]
    {
        let result = match tool {
            "CountReads" => count_reads::execute(args),
            "CountBases" => count_bases::execute(args),
            "FlagStat" => flag_stat::execute(args),
            "GetSampleName" => get_sample_name::execute(args),
            _ => Err(reference_types::Failure(
                1,
                format!("Unknown read tool {tool}"),
            )),
        };
        match result {
            Ok(()) => std::process::ExitCode::SUCCESS,
            Err(reference_types::Failure(code, reason)) => {
                if code == 1 || code == 2 {
                    eprintln!("A USER ERROR has occurred: {reason}")
                } else {
                    eprintln!("{reason}")
                }
                std::process::ExitCode::from(code)
            }
        }
    }
    #[cfg(not(feature = "htsjdk-jni"))]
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
mod reference_file_source;

#[path = "org/broadinstitute/hellbender/tools/walkers/validation/CountFalsePositives.rs"]
pub mod count_false_positives;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/DataLine.rs"]
mod data_line;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/tsv/TableWriter.rs"]
mod table_writer;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/SequenceDictionaryUtils.rs"]
mod sequence_dictionary_utils;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/engine/FeatureManager.rs"]
mod feature_manager;
#[path = "org/broadinstitute/hellbender/tools/IndexFeatureFile.rs"]
pub mod index_feature_file;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/gtf/AbstractGtfCodec.rs"]
mod gtf_codec;
#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/feature_index_lines.rs"]
mod index_lines;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/refseq/RefSeqCodec.rs"]
mod refseq_codec;
#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/xsvLocatableTable/XsvLocatableTableCodec.rs"]
mod xsv_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/AbstractBCICodec.rs"]
mod bci_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "bridge/feature_codec.rs"]
mod feature_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/BafEvidenceCodec.rs"]
mod baf_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/DepthEvidenceCodec.rs"]
mod rd_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/SplitReadEvidenceCodec.rs"]
mod sr_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/SiteDepthCodec.rs"]
mod sd_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/DiscordantPairEvidenceCodec.rs"]
mod pe_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/copynumber/SimpleCountCodec.rs"]
mod count_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/table/TableCodec.rs"]
mod table_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/sampileup/SAMPileupCodec.rs"]
mod pileup_codec;

#[cfg(feature = "htsjdk-jni")]
#[path = "org/broadinstitute/hellbender/utils/codecs/AnnotatedIntervalCodec.rs"]
mod annotated_codec;

#[path = "org/broadinstitute/hellbender/cmdline/CommandLineProgram.rs"]
mod command_line_program;
