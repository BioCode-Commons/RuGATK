//! Public FilterMutectCalls arguments, including the inherited traversal contract.
#![allow(non_snake_case)]
use crate::{failure::{Failure,HtsResult}, gatk_path::GATKPath,
    interval_filtering_vcf_writer_native::Mode, logging_utils::bindVerbosity,
    m2_filters_argument_collection::M2FiltersArgumentCollection,
    read_input_argument_collection::{bindReadValidationStringency,BoundReadPaths,READ_INDEX,READ_VALIDATION_STRINGENCY},
    read_walker_native::{bindReadRetries,filter_options::native::validateWalkerPlugins,library,sam::ReadToolOptions,ARGS as READ_OPTIONS,SEQUENCE_DICTIONARY},
    required_interval_argument_collection::ReadIntervalOptions,
    variant_walker_base_native::{enabled,OPTIONS as WALKER_OPTIONS}, threshold_calculator_native::Strategy,
    flow_based_argument_collection_native::{integerArg,doubleArg}};
use ruhtsjdk::htsjdk::samtools::util::LogLevel;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec,ParsedArguments};
use std::path::PathBuf;
const OPTIONS:&[Spec<'static>]=&[
 Spec::new("help","h",true,true),
 Spec::new("output","O",false,false),Spec::new("stats","",false,false),Spec::new("filtering-stats","",false,false),
 Spec::new("threshold-strategy","",false,false),
 Spec::new("f-score-beta","",false,false),
 Spec::new("false-discovery-rate","",false,false),
 Spec::new("initial-threshold","",false,false),
 Spec::new("mitochondria-mode","",true,false),
 Spec::new("microbial-mode","",true,false),
 Spec::new("max-events-in-region","",false,false),
 Spec::new("max-events-in-haplotype","",false,false),
 Spec::new("max-alt-allele-count","",false,false),
 Spec::new("unique-alt-read-count","unique",false,false),
 Spec::new("min-median-mapping-quality","",false,false),
 Spec::new("min-median-base-quality","",false,false),
 Spec::new("max-median-fragment-length-difference","",false,false),
 Spec::new("min-median-read-position","",false,false),
 Spec::new("max-n-ratio","",false,false),
 Spec::new("min-reads-per-strand","",false,false),
 Spec::new("min-allele-fraction","",false,false),
 Spec::new("contamination-table","",false,true),
 Spec::new("contamination-estimate","",false,false),
 Spec::new("tumor-segmentation","",false,true),
 Spec::new("orientation-bias-artifact-priors","ob-priors",false,true),
 Spec::new("log-snv-prior","",false,false),
 Spec::new("log-indel-prior","",false,false),
 Spec::new("log-artifact-prior","",false,false),
 Spec::new("normal-p-value-threshold","",false,false),
 Spec::new("min-slippage-length","",false,false),
 Spec::new("pcr-slippage-rate","",false,false),
 Spec::new("distance-on-haplotype","",false,false),
 Spec::new("long-indel-length","",false,false),
 Spec::new("variant-output-filtering","",false,false),
 Spec::new("add-output-sam-program-record","",true,false),
 Spec::new("disable-bam-index-caching","DBIC",true,false),
 Spec::new("gatk-config-file","",false,false),
 Spec::new("disable-tool-default-read-filters","disable-tool-default-read-filters",true,false),
 Spec::new("input","I",false,true).taggable(),READ_INDEX.taggable(),SEQUENCE_DICTIONARY,READ_VALIDATION_STRINGENCY,
];
pub(super) const DECLARATIONS:&[(&str,Option<&str>)]=&[
 ("output",None),("stats",None),("filtering-stats",None),
 ("threshold-strategy",Some("OPTIMAL_F_SCORE")),
 ("f-score-beta",Some("1.0")),
 ("false-discovery-rate",Some("0.05")),
 ("initial-threshold",Some("0.1")),
 ("mitochondria-mode",Some("false")),
 ("microbial-mode",Some("false")),
 ("max-events-in-region",Some("3")),
 ("max-events-in-haplotype",Some("2")),
 ("max-alt-allele-count",Some("1")),
 ("unique-alt-read-count",Some("0")),
 ("min-median-mapping-quality",Some("-1")),
 ("min-median-base-quality",Some("20")),
 ("max-median-fragment-length-difference",Some("10000")),
 ("min-median-read-position",Some("1")),
 ("max-n-ratio",Some("Infinity")),
 ("min-reads-per-strand",Some("0")),
 ("min-allele-fraction",Some("0.0")),
 ("contamination-table",None),
 ("contamination-estimate",Some("0.0")),
 ("tumor-segmentation",None),
 ("orientation-bias-artifact-priors",None),
 ("log-snv-prior",Some("-13.815510557964275")),
 ("log-indel-prior",Some("-16.11809565095832")),
 ("log-artifact-prior",Some("-2.302585092994046")),
 ("normal-p-value-threshold",Some("0.001")),
 ("min-slippage-length",Some("8")),
 ("pcr-slippage-rate",Some("0.1")),
 ("distance-on-haplotype",Some("100")),
 ("long-indel-length",Some("5")),
 ];
pub(super) struct Arguments<'a>{
 pub variant:Option<GATKPath<'a>>,pub reference:Option<GATKPath<'a>>,pub master:Option<GATKPath<'a>>,
 pub temp:Option<GATKPath<'a>>,pub reads:Option<BoundReadPaths<'a>>,pub verbosity:Option<LogLevel>,
 pub intervals:Option<ReadIntervalOptions>,pub mode:Mode,pub retries:i32,pub seconds:f64,pub shardSize:i32,
 pub model:M2FiltersArgumentCollection,pub nullStrategy:bool,
}
impl<'a> Arguments<'a>{
 pub fn specs()->Vec<Spec<'static>>{
  let mut options=OPTIONS.to_vec();ReadToolOptions::extend_inherited(&mut options);
  options.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
  options.extend(READ_OPTIONS.iter().filter(|s|matches!(s.name,"read-filter"|"inverted-read-filter"|"disable-read-filter"|"minimum-mapping-quality"|"maximum-mapping-quality")).copied());
  options.extend(library::ARGUMENTS.iter().map(|(s,_)|*s));
  for s in WALKER_OPTIONS{if !options.iter().any(|x|x.name==s.name){options.push(Spec{required:false,..*s});}}
  options.iter_mut().for_each(ReadToolOptions::preserve_flag_alias);options
 }
 pub fn bind(args:&'a ParsedArguments<'_>)->HtsResult<Self>{
  let verbosity=bindVerbosity(args.get("verbosity"))?;
  let mut model=M2FiltersArgumentCollection::default();
  let nullStrategy=args.get("threshold-strategy")==Some("null");
  model.thresholdStrategy=match args.get("threshold-strategy").unwrap_or("OPTIMAL_F_SCORE"){
   "CONSTANT"=>Strategy::CONSTANT,"FALSE_DISCOVERY_RATE"=>Strategy::FALSE_DISCOVERY_RATE,
   "OPTIMAL_F_SCORE"|"null"=>Strategy::OPTIMAL_F_SCORE,
   v=>return Err(Failure(1,format!("Argument threshold-strategy has a bad value: {v}. '{v}' is not a valid value for Strategy. Allowed values are Possible values: {{CONSTANT, FALSE_DISCOVERY_RATE, OPTIMAL_F_SCORE}} "))),
  };
  model.fScoreBeta=doubleArg(args,"f-score-beta",model.fScoreBeta)?;
  model.maxFalsePositiveRate=doubleArg(args,"false-discovery-rate",model.maxFalsePositiveRate)?;
  model.initialPosteriorThreshold=doubleArg(args,"initial-threshold",model.initialPosteriorThreshold)?;
  model.mitochondria=enabled(args,"mitochondria-mode",false);
  model.microbial=enabled(args,"microbial-mode",false);
  model.maxEventsInRegion=integerArg(args,"max-events-in-region",model.maxEventsInRegion)?;
  model.maxEventsInHaplotype=integerArg(args,"max-events-in-haplotype",model.maxEventsInHaplotype)?;
  model.numAltAllelesThreshold=integerArg(args,"max-alt-allele-count",model.numAltAllelesThreshold)?;
  model.uniqueAltReadCount=integerArg(args,"unique-alt-read-count",model.uniqueAltReadCount)?;
  model.minMedianMappingQuality=integerArg(args,"min-median-mapping-quality",model.minMedianMappingQuality)?;
  model.minMedianBaseQuality=integerArg(args,"min-median-base-quality",model.minMedianBaseQuality)?;
  model.maxMedianFragmentLengthDifference=integerArg(args,"max-median-fragment-length-difference",model.maxMedianFragmentLengthDifference)?;
  model.minMedianReadPosition=integerArg(args,"min-median-read-position",model.minMedianReadPosition)?;
  model.nRatio=doubleArg(args,"max-n-ratio",model.nRatio)?;
  model.minReadsOnEachStrand=integerArg(args,"min-reads-per-strand",model.minReadsOnEachStrand)?;
  model.minAf=doubleArg(args,"min-allele-fraction",model.minAf)?;
  model.contaminationTables=args.values("contamination-table").iter().map(PathBuf::from).collect();
  model.contaminationEstimate=doubleArg(args,"contamination-estimate",model.contaminationEstimate)?;
  model.tumorSegmentationTables=args.values("tumor-segmentation").iter().map(PathBuf::from).collect();
  model.readOrientationPriorTarGzs=args.values("orientation-bias-artifact-priors").iter().map(PathBuf::from).collect();
  model.logSNVPrior=doubleArg(args,"log-snv-prior",model.logSNVPrior)?;
  model.logIndelPrior=doubleArg(args,"log-indel-prior",model.logIndelPrior)?;
  model.initialLogPriorOfVariantVersusArtifact=doubleArg(args,"log-artifact-prior",model.initialLogPriorOfVariantVersusArtifact)?;
  model.normalPileupPValueThreshold=doubleArg(args,"normal-p-value-threshold",model.normalPileupPValueThreshold)?;
  model.minSlippageLength=integerArg(args,"min-slippage-length",model.minSlippageLength)?;
  model.slippageRate=doubleArg(args,"pcr-slippage-rate",model.slippageRate)?;
  model.maxDistanceToFilteredCallOnSameHaplotype=integerArg(args,"distance-on-haplotype",model.maxDistanceToFilteredCallOnSameHaplotype)?;
  model.longIndelLength=integerArg(args,"long-indel-length",model.longIndelLength)?;
  bindReadValidationStringency(args)?;ReadToolOptions::validate_shard_limit(args)?;
  let shardSize=integerArg(args,"max-variants-per-shard",0)?;
  let intervals=ReadIntervalOptions::bind_set(args)?;
  let sources=BoundReadPaths::bindOptionalInputs(args)?;
  let seconds=ReadToolOptions::parse_seconds(args)?;let intervals=intervals.bind_merge(args)?;
  let reference=GATKPath::fromArguments(args,"reference")?;let retries=bindReadRetries(args)?;
  let variant=GATKPath::fromArguments(args,"variant")?;let master=GATKPath::fromArguments(args,"sequence-dictionary")?;
  let intervals=intervals.bind_exclusion(args)?.bind_padding(args)?;
  let mode=match args.get("variant-output-filtering"){None|Some("null")=>Mode::Anywhere,Some(v)=>Mode::from_argument(v)?};
  if library::has_header_arguments(args){library::bind_header_arguments(args)?;}
  let temp=GATKPath::fromArguments(args,"tmp-dir")?;let reads=BoundReadPaths::bindRemaining(args,sources)?;
  if library::has_header_arguments(args){validateWalkerPlugins(args,&["WellformedReadFilter"],true)?;}
  Ok(Self{variant,reference,master,temp,reads:Some(reads),verbosity,intervals:Some(intervals),mode,retries,seconds,shardSize,model,nullStrategy})
 }
}
