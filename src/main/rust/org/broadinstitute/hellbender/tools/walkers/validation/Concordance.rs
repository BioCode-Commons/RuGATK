//! GATK 4.7.0.0 Concordance.java, summary, filter and annotated variant outputs.
#![allow(non_snake_case)]
#[path = "Concordance/output.rs"]
mod output;
use crate::{
    abstract_concordance_walker::{AbstractConcordanceWalker, TruthVersusEval},
    concordance_state::ConcordanceState::*,
    concordance_summary_record::{self, ConcordanceSummaryRecord},
    failure::{Failure, HtsResult},
    filter_analysis_record::FilterAnalysisRecord,
    variant_walker::native::{arguments, report, set_once, user},
};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFHeader,
    VCFStreamRecord::{self, Parsed},
};
use rupicard_jdk::java::util::hash_map::HashMap;
use std::{ffi::OsStr, process::ExitCode};

#[derive(Default)]
pub struct Concordance {
    snp_counts: [i64; 5],
    indel_counts: [i64; 5],
    filterAnalysis: Option<String>,
    filterAnalysisRecords: HashMap<String, FilterAnalysisRecord>,
    output: output::Output,
}

impl AbstractConcordanceWalker for Concordance {
    fn onTraversalStart(
        &mut self,
        truthHeader: &VCFHeader,
        evalHeader: &VCFHeader,
    ) -> HtsResult<()> {
        self.output.open(truthHeader, evalHeader)?;
        // Output iteration order is java.util.HashMap.values(), including
        // declared filters that did not occur in the traversed variants.
        for line in evalHeader.getFilterLines() {
            let id = line.getID();
            self.filterAnalysisRecords
                .put(id.to_owned(), FilterAnalysisRecord::new(id))
                .map_err(user)?;
        }
        Ok(())
    }

    fn makeTruthVariantFilter(record: &VCFStreamRecord) -> bool {
        // The only non-parsed form is a symbolic <NON_REF> reference block.
        matches!(record, Parsed(vc) if !vc.isFiltered() && !vc.isSymbolicOrSV())
    }

    fn areVariantsAtSameLocusConcordant(
        truth: &VCFStreamRecord,
        eval: &VCFStreamRecord,
    ) -> HtsResult<bool> {
        // Truth has passed the symbolic filter. An evaluation record whose
        // sole ALT is <NON_REF> cannot match both the allele count and ALT.
        let (Parsed(truth), Parsed(eval)) = (truth, eval) else {
            return Ok(false);
        };
        let alt = truth.getAlternateAlleles();
        let other = eval.getAlternateAlleles();
        Ok(truth.getReference() == eval.getReference()
            && alt.len() == other.len()
            && alt.first().is_some_and(|a| other.contains(a)))
    }

    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()> {
        let counts = if matches!(event.getTruthIfPresentElseEval(), Parsed(vc) if vc.isSNP()) {
            &mut self.snp_counts
        } else {
            &mut self.indel_counts
        };
        let n = &mut counts[event.state as usize];
        *n = n.wrapping_add(1);
        self.output.write(&event)?;
        // Match the operator precedence in Concordance.apply: an FFN is
        // processed even if --filter-analysis was omitted.
        if (self.filterAnalysis.is_some() && event.state == FILTERED_TRUE_NEGATIVE)
            || event.state == FILTERED_FALSE_NEGATIVE
        {
            let Some(Parsed(eval)) = event.eval else {
                return Err(Failure(
                    3,
                    "Filtered event without a filtered evaluation record".into(),
                ));
            };
            let filters = eval.getFilters();
            for filter in filters {
                let record = self
                    .filterAnalysisRecords
                    .getMut(filter)
                    .map_err(user)?
                    .ok_or_else(|| {
                        Failure(3, format!("Undefined FILTER header entry: {filter}"))
                    })?;
                Self::updateFilterAnalysisRecord(record, event.state, filters.len() == 1);
            }
        }
        Ok(())
    }
}

impl Concordance {
    fn updateFilterAnalysisRecord(
        record: &mut FilterAnalysisRecord,
        state: crate::concordance_state::ConcordanceState,
        isOnlyFilter: bool,
    ) {
        match state {
            FILTERED_TRUE_NEGATIVE => {
                record.incrementTrueNegative();
                if isOnlyFilter {
                    record.incrementUniqueTrueNegative();
                }
            }
            FILTERED_FALSE_NEGATIVE => {
                record.incrementFalseNegative();
                if isOnlyFilter {
                    record.incrementUniqueFalseNegative();
                }
            }
            _ => unreachable!("This method should only be called on a filtered ConcordanceState."),
        }
    }

    fn onTraversalSuccess(&mut self, path: &str) -> HtsResult<&'static str> {
        let row = |variant_type, counts: &[i64; 5]| ConcordanceSummaryRecord {
            variant_type,
            true_positives: counts[TRUE_POSITIVE as usize],
            false_positives: counts[FALSE_POSITIVE as usize],
            false_negatives: counts[FALSE_NEGATIVE as usize]
                .wrapping_add(counts[FILTERED_FALSE_NEGATIVE as usize]),
        };
        concordance_summary_record::write(
            path,
            &[
                row("SNP", &self.snp_counts),
                row("INDEL", &self.indel_counts),
            ],
        )?;
        if let Some(output) = &self.filterAnalysis {
            FilterAnalysisRecord::writeToFile(
                self.filterAnalysisRecords.values().map_err(user)?,
                output,
            )?;
        }
        self.output.close()?;
        Ok("SUCCESS")
    }
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut truth, mut eval, mut summary, mut filters) = (None, None, None, None);
    let mut reference = None;
    let mut output = output::Output::default();
    let intervals = arguments(args, |name, value| match name {
        "truth" => set_once(&mut truth, name, value),
        "eval" | "evaluation" => set_once(&mut eval, name, value),
        "S" | "summary" => set_once(&mut summary, name, value),
        "filter-analysis" => set_once(&mut filters, name, value),
        "R" | "reference" => set_once(&mut reference, "reference", value).map_err(|_| {
            Failure(1, "Illegal argument value: Argument 'R/reference' cannot be specified more than once.".into())
        }),
        _ => output.set(name, value),
    })?;
    let summary = summary.ok_or("Argument summary was missing")?;
    let truth = truth.ok_or("Argument truth was missing")?;
    let eval = eval.ok_or("Argument evaluation was missing")?;
    let reference = reference.filter(|&value| value != "null");
    output.commandLine(args, summary, filters, truth, eval, &intervals, reference);
    // GATK initializes and closes the optional reference even though
    // Concordance obtains its comparison dictionary from the truth file.
    let path = reference.map(crate::gatk_path::GATKPath::new).transpose()?;
    let context = path.as_ref().map(|path| {
        crate::reference_context_native::ReferenceContext::new(path.toPath()?)
    }).transpose()?;
    let use_jdk = output.enabled("use-jdk-deflater", false);
    // Both the VCF and its Tabix index use the launcher's compression
    // level. The index stream is only created when closing the writer.
    let write = || {
        let mut tool = Concordance {
            filterAnalysis: filters.map(str::to_owned),
            output,
            ..Concordance::default()
        };
        tool.traverse(truth, eval, &intervals)?;
        tool.onTraversalSuccess(summary)
    };
    let result =
        crate::gkl_bgzf::with_compression(crate::gkl_bgzf::Level::Launcher, use_jdk, write);
    let close = context.map(crate::reference_context_native::ReferenceContext::close).transpose();
    let result = result?;
    close?;
    println!("Tool returned:\n{result}");
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    // VariantWalker takes explicit pairs. Let Barclay bind the optional
    // operand and aliases before reconstructing this tool's VCF header.
    #[cfg(feature = "htsjdk-libdeflate")]
    {
        use rupicard_barclay::argparser::command_line_argument_parser::{
            ArgumentSpec, CommandLineArgumentParser,
        };
        let deflater = |s: &OsStr| {
            matches!(
                s.to_str(),
                Some(
                    "--use-jdk-deflater" | "-use-jdk-deflater" | "-jdk-deflater" | "--jdk-deflater"
                )
            )
        };
        if args.iter().any(|a| deflater(a.as_ref())) {
            let mut flag = Vec::new();
            let mut other = Vec::new();
            let mut words = args.iter().map(AsRef::as_ref).peekable();
            while let Some(word) = words.next() {
                if deflater(word) {
                    flag.push(word.to_string_lossy().into_owned());
                    if let Some(value) = words.next_if(|w| !w.as_encoded_bytes().starts_with(b"-"))
                    {
                        flag.push(value.to_string_lossy().into_owned());
                    }
                } else {
                    other.push(word);
                }
            }
            let option = [ArgumentSpec::new(
                "use-jdk-deflater",
                "jdk-deflater",
                true,
                false,
            )];
            return report(
                CommandLineArgumentParser::new(&option)
                    .parseArguments(&flag)
                    .map_err(|e| Failure(1, e.to_string()))
                    .and_then(|parsed| {
                        let value = if parsed.get("use-jdk-deflater") == Some("false") {
                            "false"
                        } else {
                            "true"
                        };
                        other.extend([OsStr::new("--use-jdk-deflater"), OsStr::new(value)]);
                        execute(&other)
                    }),
            );
        }
    }
    report(execute(args))
}
