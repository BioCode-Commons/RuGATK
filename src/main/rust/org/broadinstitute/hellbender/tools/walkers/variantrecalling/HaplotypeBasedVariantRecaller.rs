//! GATK 4.7.0.0 HaplotypeBasedVariantRecaller. Local indexed SAM and VCF inputs.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::newToOldAlleleIndexMap,
    assembly_based_caller_utils_native::{
        createAlleleMapper, getVariantsFromActiveHaplotypes, makeMergedVariantContext,
        ActiveHaplotype,
    },
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection,
    flow_based_alignment_likelihood_engine_native::FlowBasedAlignmentLikelihoodEngine,
    flow_based_hmm_engine_native::FlowBasedHMMEngine,
    haplotype_based_variant_recaller_argument_collection::HaplotypeBasedVariantRecallerArgumentCollection as Arguments,
    haplotype_caller_genotyping_engine_native::replaceSpanDels,
    haplotype_event_map_native::EventMap,
    haplotype_region_walker::{HaplotypeRegionWalker, RegionHaplotype},
    long_homopolymer_haplotype_collapsing_engine_native::LongHomopolymerHaplotypeCollapsingEngine,
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, ReadLikelihoodOptions},
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    queryname_sam::{exception, run_cli},
    read_walker_native::{
        read_filter::ReadFilter,
        sam::{sam_specs, withMappingQualityDefault},
        setReadTraversalBounds,
    },
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    smith_waterman::{Parameters, NEW_SW_PARAMETERS},
    trimmed_reads_reader::TrimmedReadsReader,
    variant_recaller_result_writer::VariantRecallerResultWriter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMRecord, SAMSequenceDictionary},
    variant::{
        variantcontext::{Allele, VariantContext},
        vcf::VCFReader,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, process::ExitCode};

enum Engine {
    Pair(PairHMMLikelihoodCalculationEngine),
    Flow(FlowBasedAlignmentLikelihoodEngine),
    FlowHMM(FlowBasedHMMEngine),
}
pub struct HaplotypeBasedVariantRecaller {
    likelihoodCalculationEngine: Engine,
    collapse: LongHomopolymerHaplotypeCollapsingEngine,
    maxMnpDistance: i32,
    disableSpanningEventGenotyping: bool,
}

struct Active {
    events: EventMap,
    index: usize,
}
impl ActiveHaplotype for Active {
    fn getEventMap(&self) -> &EventMap {
        &self.events
    }
}

impl HaplotypeBasedVariantRecaller {
    fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "MappingQualityReadFilter",
            "MappingQualityAvailableReadFilter",
            "MappedReadFilter",
            "NotSecondaryAlignmentReadFilter",
            "NotDuplicateReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NonZeroReferenceLengthAlignmentReadFilter",
            "GoodCigarReadFilter",
            "WellformedReadFilter",
        ]
    }

    pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
        let mut options = Arguments::ARGUMENTS.to_vec();
        options.extend(FlowBasedAlignmentArgumentCollection::arguments());
        options.extend([
            Spec::new("flow-assembly-collapse-hmer-size", "", false, false),
            Spec::new("flow-assembly-collapse-partial-mode", "", true, false),
            Spec::new(
                "smith-waterman-haplotype-to-reference-match-value",
                "",
                false,
                false,
            ),
            Spec::new(
                "smith-waterman-haplotype-to-reference-mismatch-penalty",
                "",
                false,
                false,
            ),
            Spec::new(
                "smith-waterman-haplotype-to-reference-gap-open-penalty",
                "",
                false,
                false,
            ),
            Spec::new(
                "smith-waterman-haplotype-to-reference-gap-extend-penalty",
                "",
                false,
                false,
            ),
            Spec::new("flow-hmm-engine-min-indel-adjust", "", false, false),
            Spec::new("flow-hmm-engine-flat-insertion-penatly", "", false, false),
            Spec::new("flow-hmm-engine-flat-deletion-penatly", "", false, false),
            Spec::new("likelihood-calculation-engine", "", false, false),
            Spec::new("dragstr-params-path", "", false, false),
            Spec::new("dont-use-dragstr-pair-hmm-scores", "", true, false),
            Spec::new(
                "enable-dynamic-read-disqualification-for-genotyping",
                "",
                true,
                false,
            ),
            Spec::new("dynamic-read-disqualification-threshold", "", false, false),
            Spec::new(
                "expected-mismatch-rate-for-read-disqualification",
                "",
                false,
                false,
            ),
            Spec::new("native-pair-hmm-threads", "", false, false),
            Spec::new("native-pair-hmm-use-double-precision", "", true, false),
            Spec::new("pair-hmm-implementation", "pairHMM", false, false),
            Spec::new("pcr-indel-model", "", false, false),
            Spec::new("pair-hmm-gap-continuation-penalty", "", false, false),
            Spec::new("base-quality-score-threshold", "", false, false),
            Spec::new("phred-scaled-global-read-mismapping-rate", "", false, false),
            Spec::new("disable-cap-base-qualities-to-map-quality", "", true, false),
            Spec::new("disable-symmetric-hmm-normalizing", "", true, false),
            Spec::new("disable-spanning-event-genotyping", "", true, false),
            Spec::new("max-mnp-distance", "mnp-dist", false, false),
        ]);
        let mut specs = sam_specs(false, &options);
        specs.retain(|s| s.name != "output");
        for s in &mut specs {
            if s.name == "input" {
                s.required = false;
            }
        }
        run_cli(argv, &specs, |args| {
            let vrArgs = Arguments::parse(args)?;
            let flag = |k| args.get(k) == Some("true");
            let int = |k: &str, default| -> HtsResult<i32> {
                match args.get(k){
                    None=>Ok(default),
                    Some(s)=>s.parse().map_err(|_|Failure(1,format!("Argument {k} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'.")))
                }
            };
            let sw = |name: &str, default: i32| -> HtsResult<i32> {
                let value = int(name, default)?;
                let is_match = name.ends_with("-match-value");
                if (is_match && value < 0) || (!is_match && value > 0) {
                    let bound = if is_match { "minimum" } else { "maximum" };
                    return Err(Failure(
                        1,
                        format!(
                            "Argument {name} has a bad value: {value}. {bound} allowed value 0"
                        ),
                    ));
                }
                Ok(value)
            };
            let model=match args.get("pcr-indel-model").unwrap_or("CONSERVATIVE"){
                "NONE"=>PCRErrorModel::NONE,
                "HOSTILE"=>PCRErrorModel::HOSTILE,
                "AGGRESSIVE"=>PCRErrorModel::AGGRESSIVE,
                "CONSERVATIVE"=>PCRErrorModel::CONSERVATIVE,
                v=>return Err(Failure(1,format!("Argument pcr-indel-model has a bad value: {v}. '{v}' is not a valid value for PCRErrorModel. Allowed values are Possible values: {{NONE, HOSTILE, AGGRESSIVE, CONSERVATIVE}} "))),
            };
            let phred = int("phred-scaled-global-read-mismapping-rate", -1)?;
            let numeric = |k: &str, default: f64| -> HtsResult<f64> {
                use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
                match args.get(k){
                    None=>Ok(default),
                    Some(s)=>parseDouble(&JStr::from(s)).map_err(|_|Failure(1,format!("Argument {k} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'.")))
                }
            };
            let defaults = ReadLikelihoodOptions::default();
            let options = ReadLikelihoodOptions {
                log10globalReadMismappingRate: if phred < 0 {
                    f64::NEG_INFINITY
                } else {
                    -0.1 * f64::from(phred)
                },
                symmetricallyNormalizeAllelesToReference: !flag(
                    "disable-symmetric-hmm-normalizing",
                ),
                dynamicDisqualification: flag(
                    "enable-dynamic-read-disqualification-for-genotyping",
                ),
                expectedErrorRatePerBase: numeric(
                    "expected-mismatch-rate-for-read-disqualification",
                    defaults.expectedErrorRatePerBase,
                )?,
                readDisqualificationScale: numeric(
                    "dynamic-read-disqualification-threshold",
                    defaults.readDisqualificationScale,
                )?,
            };
            let fbargs = FlowBasedAlignmentArgumentCollection::parse(args)?;
            let engine=match args.get("likelihood-calculation-engine").unwrap_or("PairHMM"){
                "FlowBased"=>Engine::Flow(FlowBasedAlignmentLikelihoodEngine::new(fbargs,options.log10globalReadMismappingRate)?),
                "FlowBasedHMM"=>{
                    let params=if flag("dont-use-dragstr-pair-hmm-scores"){None}else{
                        crate::dragstr_param_utils_native::parse(args.get("dragstr-params-path"))?
                    };
                    Engine::FlowHMM(FlowBasedHMMEngine::new(fbargs,int("pair-hmm-gap-continuation-penalty",10)?as i8,
                        options.log10globalReadMismappingRate,model,params,int("flow-hmm-engine-min-indel-adjust",6)?as i8,
                        int("flow-hmm-engine-flat-deletion-penatly",45)?as i8,int("flow-hmm-engine-flat-insertion-penatly",45)?as i8)?)
                }
                "PairHMM"=>{
            let mut engine=PairHMMLikelihoodCalculationEngine::new(
                int("pair-hmm-gap-continuation-penalty",10)? as i8,
                options,model,int("base-quality-score-threshold",18)? as i8,
                flag("disable-cap-base-qualities-to-map-quality"),false)?;
            if !flag("dont-use-dragstr-pair-hmm-scores"){
                if let Some(params)=crate::dragstr_param_utils_native::parse(args.get("dragstr-params-path"))?{engine=engine.withDragstrParams(params);}
            }
            let implementation=args.get("pair-hmm-implementation").unwrap_or("FASTEST_AVAILABLE");
            let implementation=crate::pairhmm_native_argument_collection::resolve_implementation(implementation);
            match implementation{
                "LOGLESS_CACHING"=>{},
                "AVX_LOGLESS_CACHING"|"AVX_LOGLESS_CACHING_OMP"=>{
                    engine=engine.withNativeArguments(PairHMMNativeArgumentCollection{
                        pairHmmNativeThreads:int("native-pair-hmm-threads",4)?,
                        useDoublePrecision:flag("native-pair-hmm-use-double-precision")
                    },implementation!="AVX_LOGLESS_CACHING")?;
                }
                "EXACT"|"ORIGINAL"=>engine=engine.withLog10PairHMM(implementation=="EXACT"),
                v=>return Err(Failure(1,format!("Argument pair-hmm-implementation has a bad value: {v}. '{v}' is not a valid value for Implementation. Allowed values are Possible values: {{EXACT, ORIGINAL, LOGLESS_CACHING, AVX_LOGLESS_CACHING, AVX_LOGLESS_CACHING_OMP, FASTEST_AVAILABLE}} "))),
            }
            Engine::Pair(engine)
                }
                v=>return Err(Failure(1,format!("Argument likelihood-calculation-engine has a bad value: {v}. '{v}' is not a valid value for Implementation. Allowed values are Possible values: {{PairHMM, FlowBased, FlowBasedHMM}} "))),
            };
            Self {
                likelihoodCalculationEngine: engine,
                collapse: LongHomopolymerHaplotypeCollapsingEngine {
                    hmerSizeThreshold: int("flow-assembly-collapse-hmer-size", 0)?.max(0) as usize,
                    partialMode: flag("flow-assembly-collapse-partial-mode"),
                    alignmentParameters: Parameters::new(
                        sw(
                            "smith-waterman-haplotype-to-reference-match-value",
                            NEW_SW_PARAMETERS.match_value,
                        )?,
                        sw(
                            "smith-waterman-haplotype-to-reference-mismatch-penalty",
                            NEW_SW_PARAMETERS.mismatch_penalty,
                        )?,
                        sw(
                            "smith-waterman-haplotype-to-reference-gap-open-penalty",
                            NEW_SW_PARAMETERS.gap_open_penalty,
                        )?,
                        sw(
                            "smith-waterman-haplotype-to-reference-gap-extend-penalty",
                            NEW_SW_PARAMETERS.gap_extend_penalty,
                        )?,
                    ),
                },
                maxMnpDistance: int("max-mnp-distance", 0)?,
                disableSpanningEventGenotyping: flag("disable-spanning-event-genotyping"),
            }
            .traverse(args, &vrArgs)
        })
    }

    fn traverse(&mut self, args: &ParsedArguments<'_>, vrArgs: &Arguments) -> HtsResult<()> {
        let spec = HtsPath::new(args.get("reference").ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.",
            )
        })?)
        .map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        let mut reference = ReferenceContext::new(path)?;
        let mut predicates = withMappingQualityDefault(args, Self::getDefaultReadFilters(), 20)?;
        let dictionary: SAMSequenceDictionary;
        // GATKTool opens and checks its input readers before the output side
        // effect. Reuse the same strict readers in the tool's indexed queries.
        let paths = args.values("input");
        let mut readsReader = TrimmedReadsReader::new(paths, path)?;
        if !paths.is_empty() && args.get("disable-sequence-dictionary-validation") != Some("true") {
            let entries = |dict: &SAMSequenceDictionary| {
                dict.getSequences()
                    .iter()
                    .map(|seq| {
                        (
                            seq.getSequenceName().unwrap_or_default().to_owned(),
                            seq.getSequenceLength(),
                        )
                    })
                    .collect::<Vec<_>>()
            };
            let refDict = entries(reference.getSequenceDictionary()?);
            for (i, input) in paths.iter().enumerate() {
                let dict = readsReader.getSamSequenceDictionary(Some(i))?;
                crate::sequence_dictionary_utils::validateDictionaries(
                    "reference",
                    &refDict,
                    "reads",
                    &entries(dict),
                    HtsPath::new(input).map_err(user)?.isCram(),
                )?;
            }
        }
        // GATKTool validates -L against the dictionary before traverse() opens the writer.
        let (mut intervals, unmapped) =
            setReadTraversalBounds(args, reference.getSequenceDictionary()?)?;
        let mut resultWriter = VariantRecallerResultWriter::new(&vrArgs.matrixCsvFile)?;
        let mut dataSource =
            FeatureDataSource::new(&vrArgs.alleleVcfFile, Some(&vrArgs.alleleVcfFile))?;
        let mut regionWalker=HaplotypeRegionWalker::new(vrArgs,path).map_err(|failure|{
            // This path is opened by SamReaderFactory, separate from the
            // GATKTool read arguments. It reports RuntimeIOException on ENOENT.
            if let Ok(file)=HtsPath::new(&vrArgs.haplotypesBamFile){
                if let Ok(path)=file.toPath(){
                    if matches!(path.metadata(),Err(e) if e.kind()==std::io::ErrorKind::NotFound){
                        return exception("htsjdk.samtools.util.RuntimeIOException",format!("java.nio.file.NoSuchFileException: {0}\nCaused by: java.nio.file.NoSuchFileException: {0}",path.display()));
                    }
                }
            }
            failure
        })?;
        dictionary = readsReader.getSamSequenceDictionary(None)?.clone();
        let mut readFilter = ReadFilter::fromList(&mut predicates, &dictionary)?;
        let noBounds =
            args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty();
        if noBounds && intervals.is_empty() && !unmapped {
            for seq in dictionary.getSequences() {
                intervals.push(
                    QueryInterval::new(seq.getSequenceIndex(), 1, seq.getSequenceLength())
                        .map_err(user)?,
                );
            }
        }
        readsReader.setReadFilter(move |read| readFilter.test(read));
        let indexed = dataSource.reader.isQueryable().map_err(user)?;
        for region in intervals {
            let intervalDict = if noBounds {
                &dictionary
            } else {
                reference.getSequenceDictionary()?
            };
            let contig = intervalDict
                .getSequenceByIndex(region.referenceIndex)
                .and_then(|seq| seq.getSequenceName())
                .ok_or_else(|| user("Missing sequence name"))?;
            if !indexed {
                return Err(user(format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",vrArgs.alleleVcfFile)));
            }
            let mut iter = dataSource
                .reader
                .query(contig, region.start, region.end)
                .map_err(user)?;
            for item in iter.by_ref() {
                let vc = item.map_err(user)?;
                let vcLoc = SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                    .map_err(user)?;
                regionWalker.forBest(&vcLoc, |best| {
                    let span = &best[0].genomeLocation;
                    let refBases =
                        reference.getBases(span.getContig(), span.getStart(), span.getEnd())?;
                    let restored = self.collapse.uncollapseHmersInHaplotypes(best, &refBases)?;
                    let (best, alignment) = if let Some(r) = &restored {
                        (r.haplotypes.as_slice(), Some(r.alignment.as_slice()))
                    } else {
                        (best, None)
                    };
                    let readsByReader = readsReader.getReads(span, &vcLoc)?;
                    self.simplifiedAssignGenotypeLikelihood(
                        best,
                        alignment,
                        &refBases,
                        span,
                        &vc,
                        readsByReader,
                        &readsReader,
                        &mut resultWriter,
                    )
                })?;
            }
            iter.close();
        }
        resultWriter.close()
    }

    fn simplifiedAssignGenotypeLikelihood(
        &mut self,
        haplotypes: &[RegionHaplotype],
        alignment: Option<&[(i32, bool)]>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        vc: &VariantContext,
        readsByReader: Vec<Vec<crate::trimmed_reads_reader::TrimmedRead>>,
        reader: &TrimmedReadsReader<'_>,
        writer: &mut VariantRecallerResultWriter,
    ) -> HtsResult<()> {
        // AssemblyResultSet uses an insertion-ordered set. Keep row identity
        // even when separate alignments have the same underlying sequence.
        let mut unique = std::collections::HashMap::with_capacity(haplotypes.len());
        let mut sequences = Vec::with_capacity(haplotypes.len());
        let mut active = Vec::with_capacity(haplotypes.len());
        let mut flow_haps = Vec::new();
        for (ordinal, hap) in haplotypes.iter().enumerate() {
            let bases = hap.bases.as_slice();
            // Each restored haplotype receives a distinct uniquenessValue.
            let identity = if alignment.is_some() { ordinal } else { 0 };
            let index = *unique.entry((bases, identity)).or_insert_with(|| {
                let i = sequences.len();
                sequences.push(bases);
                if !matches!(&self.likelihoodCalculationEngine, Engine::Pair(_)) {
                    flow_haps.push(hap);
                }
                i
            });
            let mut aligned = hap.alignment();
            if let Some(metadata) = alignment {
                (aligned.alignmentStartHapwrtRef, aligned.collapsed) = metadata[ordinal];
            }
            active.push(Active {
                index,
                events: EventMap::fromHaplotype(aligned, reference, refLoc, self.maxMnpDistance)?,
            });
        }
        // The caller passes exactly one VC to add(). Only the event at its
        // start can be rendered, independent of the number of input readers.
        let loc = vc.getStart();
        if loc < refLoc.getStart()
            || loc > refLoc.getEnd()
            || !active
                .iter()
                .any(|h| h.events.getStartPositions().any(|x| x == loc))
        {
            return Ok(());
        }
        let events = getVariantsFromActiveHaplotypes(loc, &active, true)?;
        let base = Allele::createByte(reference[(loc - refLoc.getStart()) as usize], true)
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        let replaced = replaceSpanDels(events, &base, loc)?;
        let Some(merged) = makeMergedVariantContext(&replaced)? else {
            return Ok(());
        };
        let mapper =
            createAlleleMapper(&merged, loc, &active, !self.disableSpanningEventGenotyping)?;
        let map = newToOldAlleleIndexMap(
            sequences.len(),
            mapper
                .iter()
                .map(|(_, group)| group.iter().map(|h| h.index)),
            |i| Some(*i),
            |i| i.to_string(),
        )?;
        let alleles: Vec<_> = mapper.into_iter().map(|(a, _)| a).collect();
        for (sample, group) in readsByReader.into_iter().enumerate() {
            let header = reader.getHeader(Some(sample))?;
            let prepared = match &mut self.likelihoodCalculationEngine {
                Engine::Flow(engine) => {
                    Some(engine.computeReadLikelihoods(&flow_haps, header, &group, refLoc)?)
                }
                Engine::FlowHMM(engine) => {
                    Some(engine.computeReadLikelihoods(&flow_haps, header, &group)?)
                }
                Engine::Pair(_) => None,
            };
            let mut reads: Vec<SAMRecord> = Vec::with_capacity(group.len());
            let mut lengths = Vec::with_capacity(group.len());
            for read in group {
                lengths.push(read.flowKey().map_or(0, <[i32]>::len));
                reads.push(read.record);
            }
            let mut ll = match (&mut self.likelihoodCalculationEngine, prepared) {
                (Engine::Pair(engine), _) => engine
                    .computeReadLikelihoods(&sequences, None, &[&reads], false)?
                    .remove(0),
                (_, Some(matrix)) => matrix,
                _ => unreachable!("flow matrix not prepared"),
            };
            let matrix = ll.marginalize(&map, false)?;
            writer.add(refLoc, vc, &alleles, &matrix, &reads, &lengths, header)?;
        }
        Ok(())
    }
}
