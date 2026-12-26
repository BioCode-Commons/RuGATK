//! Local structural variant truth matching using the shared concordance
//! comparator, RuPicard concordance counts and RuHTSJDK sorting/VCF codec.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::{AbstractConcordanceWalker, TruthVersusEval},
    apply_bqsr_unique_arguments::integer,
    concordance_state::ConcordanceState,
    failure::HtsResult,
    gatk_tool_native::sequences,
    multi_variant_walker_native::featureReaderError,
    queryname_sam::run_cli_with_temp,
    required_interval_argument_collection::resolveIntervals,
    sequence_dictionary_utils::{
        compareDictionaries, validateDictionaries, SequenceDictionaryCompatibility,
    },
    stratified_clustering_table_parser::tableParser,
    stratified_concordance_engine::StratifiedConcordanceEngine,
    sv_call_record::{ActiveCall, SVCallRecord},
    sv_call_record_utils::{argument, createWithIntervals},
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Args,
    sv_concordance_annotator::SVConcordanceAnnotator,
    sv_stratification_arguments::{SVStratificationEngineArgumentsCollection as Limits, CONFIG},
    sv_stratify::{addStratifyMetadata, loadStratificationConfig},
    update_vcf_sequence_dictionary_native::getMasterSequenceDictionary,
    variant_walker::native::{cursor, open, user},
    variant_walker_base_native::{internal, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    samtools::{util::SortingCollection, SAMSequenceDictionary as Dict},
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Genotype, GenotypeBuilder, GenotypesContext,
            VariantContext as VC, VariantContextBuilder as Builder, VariantContextComparator,
        },
        vcf::{
            VCFFileReader, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount as Count,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFRecordCodec, VCFStandardHeaderLines,
            VCFStreamReader, VCFStreamRecord,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{borrow::Cow, collections::HashSet, ffi::OsStr, path::Path, process::ExitCode};

const RECORDS: &str = "max-records-in-ram";
const CLUSTER: &str = "clustering-config";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(CLUSTER, "", false, false).taggable(),
    Spec::new(RECORDS, "", false, false),
    Spec::new("truth", "truth", false, false).required(),
    Spec::new("evaluation", "eval", false, false).required(),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
];
type Sorter = SortingCollection<VC, VCFRecordCodec, Box<dyn Fn(&VC, &VC) -> i32>>;
struct SVConcordance<'a, 'b> {
    args: &'a ParsedArguments<'b>,
    tmp: Option<&'a Path>,
    master: Option<Dict>,
    maxRecordsInRam: i32,
    thresholds: Option<(Limits, Args)>,
    orderError: std::rc::Rc<std::cell::RefCell<Option<crate::failure::Failure>>>,
    engine: Option<StratifiedConcordanceEngine>,
    writer: Option<Box<dyn VariantContextWriter>>,
    sortingBuffer: Option<Sorter>,
    pending: Vec<VC>,
}
fn createHeader(header: &VCFHeader) -> HtsResult<VCFHeader> {
    let mut h = VCFHeader::copy(header);
    h.addMetaDataLine(
        VCFFormatHeaderLine::new(
            "CONC_ST",
            Count::UNBOUNDED,
            Type::String,
            "The genotype concordance contingency state",
        )
        .map_err(internal)?,
    );
    h.addMetaDataLine(
        VCFFormatHeaderLine::new(
            "TRUTH_CN_EQUAL",
            1,
            Type::Integer,
            "Truth CNV copy state is equal (1=True, 0=False)",
        )
        .map_err(internal)?,
    );
    for (name, kind, description) in [
        (
            "STATUS",
            Type::String,
            "Truth status: TP/FP/FN for true positive/false positive/false negative.",
        ),
        ("GENOTYPE_CONCORDANCE", Type::Float, "Genotype concordance"),
        (
            "CNV_CONCORDANCE",
            Type::Float,
            "CNV copy number concordance",
        ),
        (
            "NON_REF_GENOTYPE_CONCORDANCE",
            Type::Float,
            "Non-ref genotype concordance",
        ),
        (
            "HET_PPV",
            Type::Float,
            "Heterozygous genotype positive predictive value",
        ),
        (
            "HET_SENSITIVITY",
            Type::Float,
            "Heterozygous genotype sensitivity",
        ),
        (
            "HOMVAR_PPV",
            Type::Float,
            "Homozygous genotype positive predictive value",
        ),
        (
            "HOMVAR_SENSITIVITY",
            Type::Float,
            "Homozygous genotype sensitivity",
        ),
        (
            "VAR_PPV",
            Type::Float,
            "Non-ref genotype positive predictive value",
        ),
        (
            "VAR_SENSITIVITY",
            Type::Float,
            "Non-ref genotype sensitivity",
        ),
        (
            "VAR_SPECIFICITY",
            Type::Float,
            "Non-ref genotype specificity",
        ),
        ("TRUTH_VID", Type::String, "Matching truth set variant id"),
        (
            "TRUTH_RECIPROCAL_OVERLAP",
            Type::Float,
            "Reciprocal overlap with truth variant",
        ),
        (
            "TRUTH_SIZE_SIMILARITY",
            Type::Float,
            "Size similarity with truth variant",
        ),
        (
            "TRUTH_DISTANCE_START",
            Type::Integer,
            "Start coordinate distance in bp to truth variant's start",
        ),
        (
            "TRUTH_DISTANCE_END",
            Type::Integer,
            "End coordinate distance in bp to truth variant's end",
        ),
    ] {
        h.addMetaDataLine(VCFInfoHeaderLine::new(name, 1, kind, description).map_err(internal)?);
    }
    for (name, kind, description) in [
        ("TRUTH_AC", Type::Integer, "Truth set allele count"),
        ("TRUTH_AN", Type::Integer, "Truth set allele number"),
        ("TRUTH_AF", Type::Float, "Truth set allele frequency"),
    ] {
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(name, Count::A, kind, description).map_err(internal)?,
        );
    }
    for name in ["AF", "AC", "AN"] {
        h.addMetaDataLine(
            VCFStandardHeaderLines::getInfoLine(name)
                .map_err(internal)?
                .clone(),
        );
    }
    addStratifyMetadata(&mut h)?;
    Ok(h)
}
fn stripTruthGenotype(g: &Genotype) -> HtsResult<Genotype> {
    let mut b = GenotypeBuilder::fromGenotypeWithAttributes(g, Default::default());
    b.phased(false).noGQ().noDP().noAD().noPL().unfiltered();
    for name in ["CN", "ECN"] {
        if let Some(value) = g.getExtendedAttribute(name) {
            b.attribute(name, value).map_err(internal)?;
        }
    }
    Ok(b.into_genotype())
}
// Keep the union of fields inspected by createWithIntervals, ActiveCall
// and annotateAlleles. The reader always retains END for locus validation.
fn truthInfo(key: &str) -> bool {
    matches!(
        key,
        "SVTYPE"
            | "CPX_INTERVALS"
            | "SVLEN"
            | "CPX_TYPE"
            | "ALGORITHMS"
            | "EVIDENCE"
            | "STRANDS"
            | "CHR2"
            | "END2"
            | "AF"
            | "AC"
            | "AN"
    )
}
fn minimizeTruthFootprint(vc: &VC, projected: bool) -> HtsResult<VC> {
    // Linkage receives coordinates and evidence from the original site.
    // Of the INFO annotations, only these three survive into the result.
    let mut b = Builder::withLocation(
        vc.getID(),
        vc.getContig(),
        i64::from(vc.getStart()),
        i64::from(vc.getEnd()),
        vc.getAlleles().to_vec(),
    );
    b.id(vc.getID());
    if projected {
        // A text truth reader already projected each call while parsing.
        // Copy the array of immutable handles, dropping the lazy input text.
        b.genotypes(GenotypesContext::copy(vc.getGenotypes()).map_err(internal)?);
    } else {
        let genotypes = vc
            .getGenotypes()
            .iterator()
            .map_err(internal)?
            .map(|g| stripTruthGenotype(g))
            .collect::<HtsResult<Vec<_>>>()?;
        b.genotypeList(genotypes);
    }
    for key in ["AC", "AF", "AN", "END"] {
        if let Some(value) = vc.getAttribute(key) {
            b.attribute(key, value.clone());
        }
    }
    b.makeOwned().map_err(internal)
}
fn checkOrder(eval: &VCFHeader, truth: &VCFHeader) -> HtsResult<()> {
    let entries = |h: &VCFHeader| {
        sequences(
            &h.getSequenceDictionary()
                .map_err(internal)?
                .unwrap_or_else(Dict::new),
        )
    };
    let e = entries(eval)?;
    let t = entries(truth)?;
    validateDictionaries("eval", &e, "truth", &t, false)?;
    if compareDictionaries(&e, &t, true) == SequenceDictionaryCompatibility::OUT_OF_ORDER {
        let names = |v: &[(String, i32)]| {
            v.iter()
                .map(|(k, _)| k.as_str())
                .collect::<Vec<_>>()
                .join(", ")
        };
        return Err(user(format!("Input files eval and truth have incompatible contigs: The relative ordering of the common contigs in eval and truth is not the same; to fix this please see: (https://www.broadinstitute.org/gatk/guide/article?id=1328),  which describes reordering contigs in BAM and VCF files..\n  eval contigs = [{}]\n  truth contigs = [{}]",names(&e),names(&t))));
    }
    Ok(())
}
impl AbstractConcordanceWalker for SVConcordance<'_, '_> {
    fn makeTruthVariantFilter(_: &VCFStreamRecord) -> bool {
        true
    }
    fn areVariantsAtSameLocusConcordant(
        _: &VCFStreamRecord,
        _: &VCFStreamRecord,
    ) -> HtsResult<bool> {
        Ok(true)
    }
    fn onTraversalStart(&mut self, truth: &VCFHeader, eval: &VCFHeader) -> HtsResult<()> {
        let args = self.args;
        let dict = self
            .master
            .as_ref()
            .ok_or_else(|| user("Reference sequence dictionary required"))?;
        checkOrder(eval, truth)?;
        // AbstractConcordanceWalker favors the truth header dictionary.
        // The reference dictionary is only used for coordinates and linkage.
        let mut writerDict = truth.getSequenceDictionary().map_err(internal)?;
        self.writer = Some(VariantWalkerBase::createVCFWriterWithDictionary(
            args,
            &mut writerDict,
            args.get("output").ok_or("Missing output")?,
        )?);
        let header = createHeader(eval)?;
        self.writer
            .as_mut()
            .ok_or("Missing writer")?
            .writeHeader(&header)
            .map_err(writerError)?;
        if self.maxRecordsInRam <= 0 {
            return Err(argument("maxRecordsInRam must be > 0"));
        }
        let coord = header.getVCFRecordComparator().map_err(internal)?;
        let issue = self.orderError.clone();
        let sorter = SortingCollection::newInstanceFromPaths(
            VCFRecordCodec::withMissingFields(header, true).map_err(internal)?,
            Box::new(move |a: &VC, b: &VC| {
                coord.compare(a, b).unwrap_or_else(|error| {
                    issue.borrow_mut().get_or_insert_with(|| internal(error));
                    0
                })
            }) as Box<dyn Fn(&VC, &VC) -> i32>,
            self.maxRecordsInRam,
            [self
                .tmp
                .map(Path::to_path_buf)
                .unwrap_or_else(std::env::temp_dir)],
        )
        .map_err(internal)?;
        self.sortingBuffer = Some(sorter);
        let samples: HashSet<_> = truth.getGenotypeSamples().iter().collect();
        let annotator = SVConcordanceAnnotator::new(
            eval.getGenotypeSamples()
                .iter()
                .filter(|s| samples.contains(*s))
                .cloned()
                .collect(),
        )?;
        if args.has(CONFIG) != args.has(CLUSTER) {
            return Err(user("Bad input: Both --stratify-config and --clustering-config must be used together, but only one was specified."));
        }
        let conf = args
            .get(CLUSTER)
            .map(tableParser)
            .transpose()?
            .unwrap_or_default();
        let strata = args
            .has(CONFIG)
            .then(|| loadStratificationConfig(args, dict))
            .transpose()?;
        let (thresholds, params) = self
            .thresholds
            .take()
            .ok_or("Missing clustering thresholds")?;
        self.engine = Some(StratifiedConcordanceEngine::new(
            conf, strata, thresholds, params, annotator,
        )?);
        Ok(())
    }
    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()> {
        for (entry, truth) in [(event.truth, true), (event.eval, false)] {
            if let Some(record) = entry {
                self.addBorrowedRecord(record, truth)?;
            }
        }
        self.sortPending()
    }
    fn applyWithOwnedEval(
        &mut self,
        truth: Option<&VCFStreamRecord>,
        eval: VCFStreamRecord,
        _: ConcordanceState,
    ) -> HtsResult<()> {
        if let Some(record) = truth {
            self.addBorrowedRecord(record, true)?;
        }
        let VCFStreamRecord::Parsed(vc) = eval else {
            return Err(argument("Reference blocks are not structural variants"));
        };
        self.addRecord(Cow::Owned(*vc), false)?;
        self.sortPending()
    }
}
impl SVConcordance<'_, '_> {
    fn addBorrowedRecord(&mut self, record: &VCFStreamRecord, truth: bool) -> HtsResult<()> {
        let VCFStreamRecord::Parsed(vc) = record else {
            return Err(argument("Reference blocks are not structural variants"));
        };
        self.addRecord(Cow::Borrowed(vc.as_ref()), truth)
    }
    fn addRecord(&mut self, vc: Cow<'_, VC>, truth: bool) -> HtsResult<()> {
        let dict = self.master.as_ref().ok_or("Missing dictionary")?;
        let engine = self.engine.as_mut().ok_or("Missing engine")?;
        let mut intervals = Vec::new();
        let projection = createWithIntervals(&vc, dict, Some(&mut intervals))?;
        let length = dict
            .getSequence(projection.contigA)
            .ok_or("Unknown contig")?
            .getSequenceLength();
        if truth {
            let compact = minimizeTruthFootprint(
                &vc,
                !VCFFileReader::isBCF(self.args.get("truth").ok_or("Missing input")?),
            )?;
            let active = ActiveCall::new(&projection, &vc, compact, intervals)?;
            return engine.add(&projection, active, true, length, &mut self.pending);
        }
        // Only the two short contig names are borrowed from the evaluation
        // context. Detach them so the pending call can own the full INFO map.
        let contig = projection.contigA.to_owned();
        let site = SVCallRecord {
            contigA: &contig,
            contigB: Cow::Owned(projection.contigB.into_owned()),
            ..projection
        };
        let prepare = ActiveCall::prepare(&site, &vc, intervals);
        let active = prepare(vc.into_owned());
        engine.add(&site, active, false, length, &mut self.pending)
    }
    fn sortPending(&mut self) -> HtsResult<()> {
        let buffer = self.sortingBuffer.as_mut().ok_or("Missing sort buffer")?;
        for v in self.pending.drain(..) {
            buffer.add(v).map_err(internal)?;
            if let Some(error) = self.orderError.borrow_mut().take() {
                return Err(error);
            }
        }
        Ok(())
    }
    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        self.engine
            .as_mut()
            .ok_or("Missing engine")?
            .flush(true, &mut self.pending)?;
        self.sortPending()?;
        let buffer = self.sortingBuffer.as_mut().ok_or("Missing sort buffer")?;
        let writer = self.writer.as_mut().ok_or("Missing writer")?;
        let mut it = buffer.iterator().map_err(internal)?;
        if let Some(error) = self.orderError.borrow_mut().take() {
            return Err(error);
        }
        while it.hasNext() {
            let v = it.nextOrError().map_err(internal)?;
            if let Some(error) = self.orderError.borrow_mut().take() {
                return Err(error);
            }
            writer.add(v).map_err(writerError)?;
        }
        it.close();
        Ok(())
    }
    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(buffer) = &mut self.sortingBuffer {
            buffer.cleanup();
        }
        if let Some(mut writer) = self.writer.take() {
            writer.close().map_err(writerError)?;
        }
        Ok(())
    }
    fn walk(&mut self) -> HtsResult<()> {
        let args = self.args;
        let limited = args.has("intervals") || args.has("exclude-intervals");
        let load = |key: &str| -> HtsResult<VCFStreamReader> {
            let file = args.get(key).ok_or("Missing input")?;
            let path = Path::new(file);
            if !path.exists() {
                if key == "truth" {
                    return Err(argument(format!(
                        "Truth variants file {file} does not exist or is not readable."
                    )));
                }
                return open(file, limited);
            }
            // stripTruthGenotype keeps CN and ECN from the extended
            // fields. Avoid constructing and then discarding the rest.
            if key == "truth" {
                VCFStreamReader::openProjectedVCF(path, None, limited, truthInfo, &["CN", "ECN"])
            } else {
                VCFStreamReader::openWithRequirement(path, None, limited)
            }
            .map_err(|e| featureReaderError(path, e))
        };
        let mut truth = load("truth")?;
        let mut eval = load("evaluation")?;
        let input = truth
            .getHeader()
            .getSequenceDictionary()
            .map_err(internal)?
            .ok_or("Missing truth dictionary")?;
        let comparator = VariantContextComparator::fromDictionary(&input).map_err(internal)?;
        let specs = args
            .values("intervals")
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        let ranges = if limited {
            resolveIntervals(&specs, args, &input)?
        } else {
            Vec::new()
        };
        self.onTraversalStart(truth.getHeader(), eval.getHeader())?;
        let mut previous = None;
        for i in 0..if limited { ranges.len() } else { 1 } {
            self.concordanceIterator(
                &comparator,
                cursor(&mut truth, ranges.get(i))?,
                cursor(&mut eval, ranges.get(i))?,
                previous,
            )?;
            previous = ranges.get(i);
        }
        truth.close().map_err(user)?;
        eval.close().map_err(user)?;
        self.onTraversalSuccess()
    }
}
fn execute(args: &ParsedArguments, tmp: Option<&Path>) -> HtsResult<()> {
    let max = args
        .get(RECORDS)
        .map(|v| integer(RECORDS, v))
        .transpose()?
        .unwrap_or(1000);
    let params = Args::new(args)?;
    let limits = Limits::new(args)?;
    let master = args
        .get("sequence-dictionary")
        .map(getMasterSequenceDictionary)
        .transpose()?;
    let mut tool = SVConcordance {
        args,
        tmp,
        master,
        maxRecordsInRam: max,
        orderError: Default::default(),
        thresholds: Some((limits, params)),
        engine: None,
        writer: None,
        sortingBuffer: None,
        pending: Vec::new(),
    };
    tool.walk().and(tool.closeTool())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options = OPTIONS.to_vec();
    options.extend(crate::sv_cluster_arguments::options());
    options.extend(crate::optional_sv_stratification_arguments::options());
    options.extend(
        crate::variant_walker_base_native::OPTIONS
            .iter()
            .filter(|s| s.name != "variant")
            .copied(),
    );
    run_cli_with_temp(args, &options, crate::gkl_bgzf::Level::Launcher, execute)
}
