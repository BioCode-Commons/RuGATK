//! Evaluation of local tracks using GATK's grouped traversal and report format.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    queryname_sam::run_cli_with_temp,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{
        variantcontext::{VariantContext as VC, VariantType},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, path::Path, process::ExitCode};
#[path = "stratifications/AlleleCount.rs"]
mod allele_count;
#[path = "stratifications/AlleleFrequency.rs"]
mod allele_frequency;
#[path = "AlleleFrequencyQC.rs"]
pub(crate) mod allele_frequency_qc;
#[path = "util/Analysis.rs"]
mod analysis;
#[path = "util/AnalysisModuleScanner.rs"]
mod analysis_module_scanner;
#[path = "util/DataPoint.rs"]
mod data_point;
#[path = "util/Molten.rs"]
mod molten;
#[path = "VariantEvalArgumentCollection.rs"]
mod arguments;
#[path = "stratifications/CompFeatureInput.rs"]
mod comp_feature_input;
#[path = "evaluators/CompOverlap.rs"]
mod comp_overlap;
#[path = "util/VariantEvalContext.rs"]
mod variant_eval_context;
#[path = "util/EvaluationContext.rs"]
mod context;
#[path = "stratifications/Contig.rs"]
mod contig;
#[path = "evaluators/CountVariants.rs"]
mod count;
#[path = "stratifications/CpG.rs"]
mod cpg;
#[path = "stratifications/Degeneracy.rs"]
mod degeneracy;
#[path = "VariantEvalEngine.rs"]
mod engine;
#[path = "stratifications/EvalFeatureInput.rs"]
mod eval_feature_input;
#[path = "evaluators/VariantEvaluator.rs"]
mod evaluator;
#[path = "stratifications/Family.rs"]
mod family;
#[path = "stratifications/Filter.rs"]
mod filter;
#[path = "stratifications/FilterType.rs"]
mod filter_type;
#[path = "stratifications/FunctionalClass.rs"]
mod functional_class;
#[path = "evaluators/GenotypeFilterSummary.rs"]
mod genotype_filter;
#[path = "evaluators/IndelLengthHistogram.rs"]
mod histogram;
#[path = "evaluators/IndelSummary.rs"]
mod indel;
#[path = "stratifications/IndelSize.rs"]
mod indel_size;
#[path = "stratifications/IntervalStratification.rs"]
mod interval_stratification;
#[path = "stratifications/JexlExpression.rs"]
mod jexl_expression;
#[path = "util/SnpEffUtil.rs"]
mod snp_eff_util;
#[path = "util/SortableJexlVCMatchExp.rs"]
mod sortable_jexl;
#[path = "evaluators/StandardEval.rs"]
mod standard_eval;
#[path = "stratifications/RequiredStratification.rs"]
mod required_stratification;
#[path = "stratifications/StandardStratification.rs"]
mod standard_stratification;
#[path = "stratifications/manager/Stratifier.rs"]
mod stratifier;
#[path = "stratifications/manager/StratNode.rs"]
mod strat_node;
#[path = "stratifications/manager/StratNodeIterator.rs"]
mod strat_node_iterator;
#[path = "stratifications/manager/StratificationManager.rs"]
mod manager;
#[path = "evaluators/MendelianViolationEvaluator.rs"]
mod mendelian;
#[path = "evaluators/MetricsCollection.rs"]
mod metrics;
#[path = "evaluators/PrintMissingComp.rs"]
mod missing_comp;
#[path = "evaluators/MultiallelicSummary.rs"]
mod multi;
#[path = "stratifications/Novelty.rs"]
mod novelty;
#[path = "stratifications/OneBPIndel.rs"]
mod one_bp;
#[path = "stratifications/Sample.rs"]
mod sample;
#[path = "stratifications/SnpEffPositionModifier.rs"]
mod snp_eff_position_modifier;
#[path = "stratifications/VariantStratifier.rs"]
mod strat;
#[path = "evaluators/VariantSummary.rs"]
mod summary;
#[path = "stratifications/TandemRepeat.rs"]
mod tandem;
#[path = "evaluators/ThetaVariantEvaluator.rs"]
mod theta;
#[path = "evaluators/TiTvVariantEvaluator.rs"]
mod titv;
#[path = "evaluators/ValidationReport.rs"]
mod validation;
#[path = "evaluators/VariantAFEvaluator.rs"]
mod variant_af;
#[path = "stratifications/VariantType.rs"]
mod variant_type;
#[path = "VariantEvalReportWriter.rs"]
mod writer;
use arguments::VariantEvalArgumentCollection;
fn traverseGroups(
    readers: &mut [VCFFileReader],
    dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    intervals: Option<&[crate::simple_interval::SimpleInterval]>,
    startsOnly: bool,
    retainSource: bool,
    mut apply: impl FnMut(&[Vec<VC>], Option<usize>) -> HtsResult<()>,
) -> HtsResult<()> {
    if !retainSource || readers.len() == 1 {
        return crate::multi_variant_walker_grouped_on_start::traverse(
            readers, dictionary, intervals, startsOnly, |group| apply(group, None),
        );
    }
    // HTSJDK's merging iterator keeps a heap between positions. At a
    // tied start its first record need not be from the first input file.
    let mut group: Vec<_> = readers.iter().map(|_| Vec::new()).collect();
    crate::multi_variant_data_source_native::getMergedIteratorWithSource(
        readers,
        dictionary,
        intervals,
        startsOnly,
        |i, vc| (i, vc),
        |records| {
            let first = records.first().map(|(i, _)| *i);
            for (index, row) in records.drain(..) {
                group[index].push(row);
            }
            apply(&group, first)?;
            group.iter_mut().for_each(Vec::clear);
            Ok(())
        },
    )
}

fn traverse(args: &ParsedArguments, mut qc: Option<allele_frequency_qc::AlleleFrequencyQC>) -> HtsResult<()> {
    let mut reference =
        ReferenceContext::new(Path::new(args.get("reference").ok_or("Missing reference")?))?;
    let dict = reference.getSequenceDictionary()?;
    let dictionary = sequences(dict)?;
    let inputs = arguments::tracks(args)?;
    let mut readers: Vec<VCFFileReader> = Vec::new();
    let mut keys = std::collections::HashMap::new();
    let mut samples = Vec::new();
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let limited = !specs.is_empty() || args.has("exclude-intervals");
    for track in &inputs {
        let input = HtsPath::new(track.path).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!(
                "Couldn't read file file://{}. Error was: It doesn't exist.",
                std::path::absolute(&path).map_err(user)?.display()
            )));
        }
        let mut reader = VCFFileReader::withRequirement(&path, false).map_err(user)?;
        if limited && !reader.isQueryable().map_err(user)? {
            return Err(user(format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",path.display())));
        }
        if let Some(d) = reader
            .getFileHeader()
            .getSequenceDictionary()
            .map_err(user)?
        {
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference",
                &dictionary,
                "variant",
                &sequences(&d)?,
                false,
            )?;
        }
        // MultiVariantDataSource keys headers by the explicit source name,
        // falling back to its absolute local path independently of display names.
        let key = match track.tag {
            Some(tag) => tag.to_owned(),
            None => std::path::absolute(&path)
                .map_err(user)?
                .display()
                .to_string(),
        };
        if let Some(first) = keys.insert(key.clone(), readers.len()) {
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalStateException",
                format!(
                    "Duplicate key {key} (attempted merging values {} and {})",
                    readers[first].getFileHeader(),
                    reader.getFileHeader()
                ),
            ));
        }
        if track.eval {
            samples.extend_from_slice(reader.getFileHeader().getGenotypeSamples());
        }
        readers.push(reader);
    }
    samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    samples.dedup();
    let ranges = resolveIntervals(&specs, args, dict)?;
    let output = args.get("output").ok_or("Missing output")?;
    let alleleFrequencyQC = qc.is_some();
    let reportPath = if let Some(qc) = &mut qc {
        qc.onTraversalStart(&readers)?;
        qc.outFile.as_path()
    } else {
        Path::new(output)
    };
    ruhtsjdk::htsjdk::samtools::util::IOUtil::assertFileIsWritable(reportPath)
        .map_err(|e| crate::queryname_sam::exception(e.className(), e))?;
    let options = VariantEvalArgumentCollection::new(
        args, inputs, samples, &readers, alleleFrequencyQC,
    )?;
    let needCpG = options.strata.contains(&strat::Stratifier::CpG);
    let needTandem = options.strata.contains(&strat::Stratifier::TandemRepeat);
    // The walker needs immutable access to the dictionary while a
    // reference-dependent stratifier updates the cached bases.
    let (traversalDict, mut basesReader) = if needCpG || needTandem {
        (
            std::borrow::Cow::Owned(reference.getSequenceDictionary()?.clone()),
            Some(&mut reference),
        )
    } else {
        (
            std::borrow::Cow::Borrowed(reference.getSequenceDictionary()?),
            None,
        )
    };
    let needInterval = options
        .strata
        .contains(&strat::Stratifier::IntervalStratification);
    let mut intervals = interval_stratification::new(args, needInterval)?;
    let mut state = engine::VariantEvalEngine::new(options, &ranges)?;
    // MultiVariantWalkerGroupedOnStart flushes a group while visiting the
    // first record at the next start. MultiVariantWalker.traverse includes
    // this record in the exception. The final flush is outside that catch.
    let mut pending: Option<Failure> = None;
    traverseGroups(
        &mut readers,
        &traversalDict,
        limited.then_some(&ranges),
        args.get("ignore-variants-starting-outside-interval") == Some("true"),
        alleleFrequencyQC,
        |group, firstSource| {
            if let Some(failure) = pending.take() {
                let i = firstSource
                    .or_else(|| group.iter().position(|rows| !rows.is_empty()))
                    .ok_or("Empty variant group")?;
                let next = group[i].first().ok_or("Empty variant group")?;
                let source = keys
                    .iter()
                    .find_map(|(key, &index)| (index == i).then_some(key.as_str()))
                    .ok_or("Missing variant source")?;
                let record =
                    ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder::fromVariant(
                        next,
                    )
                    .source(source)
                    .make()
                    .map_err(user)?;
                return Err(crate::queryname_sam::exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!(
                        "Exception thrown at {}:{} {record}\nCaused by: {}",
                        next.getContig(),
                        next.getStart(),
                        if failure.0 == 2 {
                            format!(
                                "org.broadinstitute.hellbender.exceptions.UserException: {}",
                                failure.1
                            )
                        } else {
                            failure.1
                        }
                    ),
                ));
            }
            // One reference window per start, shared by all tracks and samples.
            // TandemRepeat uses the anchor plus 50 forward bases only for indels.
            let pad = if needTandem
                && group
                    .iter()
                    .flatten()
                    .any(|vc| vc.isIndel() || vc.isMixed())
            {
                50
            } else if needCpG {
                1
            } else {
                0
            };
            let bases = if let Some(reference) = basesReader.as_mut().filter(|_| pad > 0) {
                let first = group.iter().flatten().next().ok_or("Empty variant group")?;
                reference.getBases(
                    first.getContig(),
                    first.getStart(),
                    first.getStart().saturating_add(pad),
                )?
            } else {
                std::borrow::Cow::Borrowed(&[][..])
            };
            pending = state
                .apply(
                    group,
                    &bases,
                    if needInterval {
                        intervals.as_deref_mut()
                    } else {
                        None
                    },
                )
                .err();
            Ok(())
        },
    )?;
    if let Some(failure) = pending {
        return Err(failure);
    }
    for mut reader in readers {
        reader.close().map_err(user)?;
    }
    if let Some(reader) = intervals.as_mut() {
        reader.close()?;
    }
    reference.close()?;
    state.finalizeReport(reportPath)?;
    if let Some(qc) = qc {
        qc.onTraversalSuccess(output)?;
    }
    Ok(())
}
pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    run_cli_with_temp(
        argv,
        arguments::FIELDS,
        crate::gkl_bgzf::Level::Launcher,
        |args, _| traverse(args, None),
    )
}
