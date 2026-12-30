//! Native FilterMutectCalls entry over the shared four-pass variant lifecycle.
#![allow(non_snake_case)]
#[path="FilterMutectCalls/arguments.rs"] mod arguments;
#[path="FilterMutectCalls/header.rs"] mod header;
use arguments::{Arguments,DECLARATIONS};
use crate::{
 command_line_program_native::{checkedBoundTempPath,warnEnabled},
 counting_variant_filter::CountingVariantFilter,
 failure::{Failure,HtsResult},gatk_path::GATKPath,
 interval_filtering_vcf_writer_native::{IntervalFilteringVcfWriter,Mode},
 logging_utils::{infoEnabled,withBoundVerbosity,LoggingUtils},
 multiple_pass_variant_walker::{self,MultiplePassVariantWalker},
 mutect2_filtering_engine_native::{buildFiltersList,FilteringPasses,Mutect2FilteringEngine},
 progress_meter::ProgressMeter,
 queryname_sam::{exception,withCheckedTempPath,withParsedArguments},
 read_walker_native::{filter_options::native::checkResolvedInstances,library,ReadsPathDataSource},
 reference_context_native::ReferenceContext,simple_interval::SimpleInterval,
 somatic_clustering_model::SomaticClusteringModel,
 threshold_calculator_native::ThresholdCalculator,
 train_variant_annotations_model::TemporaryFiles,
 variant_walker::native::user,
 variant_walker_base_native::{enabled,internal,writerError,VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{io::IOPath,samtools::util::LogLevel,variant::{
 variantcontext::{VariantContext,writer::VariantContextWriter},vcf::VCFMetadataLine,
}};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{cell::RefCell,ffi::OsStr,path::{Path,PathBuf},process::ExitCode};
const TOOL:&str="FilterMutectCalls";
fn info(message:std::fmt::Arguments<'_>){if infoEnabled(){LoggingUtils::logDuringParsing(LogLevel::INFO,TOOL,message);}}

// Only directories created by this traversal are recursively cleaned. Archive
// decoding and its path validation remain in the shared native IOUtils API.
#[derive(Default)]
struct OrientationDirectories(Vec<TemporaryFiles>);
impl OrientationDirectories{
 fn extract(&mut self,archives:&[PathBuf],temp:Option<&Path>)->HtsResult<Vec<PathBuf>>{
  let mut tables=Vec::new();
  for archive in archives{
   let directory=TemporaryFiles::createTempDirectory(temp,|id|format!("extract{}-{id}",std::process::id()))?;
   self.0.push(directory);let path=self.0.last().unwrap().directory();
   crate::io_utils::extractTarGz(archive,path,false)?;
   // File.listFiles is top-level and does not select by extension. Preserve
   // filesystem enumeration rather than imposing an unrelated sort order.
   for entry in std::fs::read_dir(path).map_err(internal)?{tables.push(entry.map_err(internal)?.path());}
  }
  Ok(tables)
 }
}
impl Drop for OrientationDirectories{fn drop(&mut self){for d in &self.0{let _=std::fs::remove_dir_all(d.directory());}}}

struct Traversal<'a,'w>{passes:FilteringPasses<'a>,writer:&'w mut dyn VariantContextWriter,stats:PathBuf,hasReads:bool}
impl MultiplePassVariantWalker for Traversal<'_,'_>{
 fn numberOfPasses(&self)->i32{4}
 fn nthPassApply(&mut self,variant:VariantContext,_:&SimpleInterval,n:i32)->HtsResult<()>{
  if n<=2{self.passes.accumulateData(&variant)}else{
   self.writer.add(self.passes.applyFiltersAndAccumulateOutputStats(&variant)?).map_err(writerError)
  }
 }
 fn afterNthPass(&mut self,n:i32)->HtsResult<()>{
  if n<2{self.passes.learnParameters()}else if n==2{self.passes.learnThreshold()}else{self.passes.writeFilteringStats(&self.stats)}
 }
 fn readFilterSummary(&self)->String{format!("No reads filtered by: {}",if self.hasReads{"WellformedReadFilter"}else{"AllowAllReadsReadFilter"})}
}

fn defaultStats(args:&ParsedArguments<'_>,variant:&GATKPath<'_>)->HtsResult<PathBuf>{
 if let Some(raw)=args.get("stats").filter(|s|*s!="null"){return Ok(PathBuf::from(raw));}
 // FeatureInput.toString() makes the input absolute and keeps a user tag.
 let path=variant.asHtsPath().toPath().map_err(user)?;
 let path=std::path::absolute(path).map_err(internal)?;
 let mut name=String::new();if let Some(tag)=variant.getTag(){name.push_str(tag);name.push(':');}
 name.push_str(&path.to_string_lossy());name.push_str(".stats");Ok(PathBuf::from(name))
}

fn filter(
 args:&ParsedArguments<'_>,bound:&mut Arguments<'_>,walker:&mut VariantWalkerBase,
 reference:&mut ReferenceContext,hasReads:bool,temp:Option<&Path>,
)->HtsResult<()>{
 if bound.mode!=Mode::Anywhere && args.values("intervals").is_empty()&&args.values("exclude-intervals").is_empty(){
  return Err(Failure(1,"Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
 }
 let mut meter=ProgressMeter::with_disabled(bound.seconds,!infoEnabled())?;meter.setRecordLabel("variants")?;
 info(format_args!("Done initializing engine"));crate::utils::resetRandomGenerator();
 let mut command:Vec<VCFMetadataLine>=Vec::new();
 crate::variant_walker_base_native::getDefaultToolVCFHeaderLines(&mut command,args,TOOL,DECLARATIONS)?;
 let header=header::outputHeader(walker.getHeaderForVariants(),command)?;
 let output=args.get("output").filter(|s|*s!="null").ok_or_else(||exception("java.lang.NullPointerException",""))?;
 let mut dictionary=walker.getBestAvailableSequenceDictionary().cloned();
 let raw=VariantWalkerBase::writerWithOptions(args,&mut dictionary,output,false,true,
  (bound.shardSize>0).then_some(bound.shardSize))?;
 let intervals=walker.getIntervals().to_vec();
 let mut underlying=None;
 let mut writer:Box<dyn VariantContextWriter+'_>=if bound.mode==Mode::Anywhere{raw}else{let destination=underlying.insert(raw);Box::new(IntervalFilteringVcfWriter::new(destination.as_mut(),&intervals,bound.mode,infoEnabled())?)};
 let run=(||->HtsResult<()>{
  writer.writeHeader(&header).map_err(writerError)?;
  let stats=defaultStats(args,bound.variant.as_ref().ok_or_else(||exception("java.lang.IllegalArgumentException","object cannot be null."))?)?;
  let engine=Mutect2FilteringEngine::fromHeader(&header);
  let model=RefCell::new(SomaticClusteringModel::withStats(bound.model.getLogSnvPrior(),bound.model.getLogIndelPrior(),bound.model.initialLogPriorOfVariantVersusArtifact,&stats)?);
  let mut dirs=OrientationDirectories::default();
  let filters=buildFiltersList(&mut bound.model,&engine,&model,reference,|archives|dirs.extract(archives,temp))?;
  if !stats.exists(){return Err(user(format!("Mutect stats table {} not found.  When Mutect2 outputs a file calls.vcf it also creates a calls.vcf.stats file.  Perhaps this file was not moved along with the vcf, or perhaps it was not delocalized from a virtual machine while running in the cloud.",stats.display())));}
  let threshold=ThresholdCalculator::newNullable((!bound.nullStrategy).then_some(bound.model.thresholdStrategy),bound.model.initialPosteriorThreshold,bound.model.maxFalsePositiveRate,bound.model.fScoreBeta);
  let passes=FilteringPasses::new(&engine,&model,&filters,threshold);
  let statOutput=args.get("filtering-stats").filter(|s|*s!="null").map(PathBuf::from).unwrap_or_else(||PathBuf::from(format!("{output}.filteringStats.tsv")));
  meter.start()?;
  if hasReads&&library::has_header_arguments(args){checkResolvedInstances(args)?;library::initialize_header_arguments(args)?;}
  let mut traversal=Traversal{passes,writer:writer.as_mut(),stats:statOutput,hasReads};
  let filter=CountingVariantFilter::fromList(None);
  multiple_pass_variant_walker::traverse(&mut traversal,walker,&filter,&mut meter,TOOL)?;
  meter.stop()
 })();
 let close=writer.close().map_err(writerError);run.and(close)
}

fn execute(args:&ParsedArguments<'_>,mut bound:Arguments<'_>,temp:Option<&Path>)->HtsResult<()>{
 let _inflater=rupicard_core::helpers::hts_records::native_inflater(args.get("use-jdk-inflater")==Some("true")).map_err(|e|Failure(3,e.to_string()))?;
 info(format_args!("Initializing engine"));
 let mut reference=None;let mut reads=None;let mut walker=None;
 let run=(||->HtsResult<()>{
  let master=bound.master.as_ref().map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
  let referenceFile=bound.reference.as_ref().map(|p|p.asHtsPath().toPath().map(Path::to_path_buf)).transpose().map_err(user)?;
  let referencePath=referenceFile.as_deref();
  reference=referencePath.map(ReferenceContext::new).transpose()?;
  // Move only the optional read binding, retaining all other bound values.
  let readBinding=bound.reads.take().expect("read bindings consumed once");
  if !readBinding.sources.is_empty(){reads=Some(ReadsPathDataSource::openBound(args,referencePath,true,readBinding)?);}
  let inputs=reads.as_ref().map(|r|(r.getHeader().getSequenceDictionary(),r.has_cram));
  let active=walker.insert(VariantWalkerBase::newForTraversal(args,&mut Vec::new(),bound.intervals.take().expect("interval bindings consumed once"),bound.variant.as_ref().map(GATKPath::asHtsPath),reference.as_ref(),master.as_ref(),inputs,temp)?);
  let reference=reference.as_mut().ok_or_else(||user("A reference file is required"))?;
  filter(args,&mut bound,active,reference,reads.is_some(),temp)
 })();
 info(format_args!("Shutting down engine"));
 let closeReference=reference.map_or(Ok(()),ReferenceContext::close);
 let closeReads=reads.as_mut().map_or(Ok(()),|r|r.close());
 let closeFeatures=walker.map_or(Ok(()),VariantWalkerBase::close);
 run.and(closeReference).and(closeReads).and(closeFeatures)
}

fn run_tool(args:&[impl AsRef<OsStr>])->HtsResult<()>{
 let usage=crate::main_program::ToolUsage::FilterMutectCalls;let specs=Arguments::specs();
 withParsedArguments(args,&specs,Some(usage),|parsed|{
  let bound=Arguments::bind(parsed).inspect_err(|_|usage.print_parse_error_usage())?;
  // Required arguments are checked after plugin resolution. Its usage page
  // includes only the conditional arguments of the selected read filters.
  for name in ["output","reference","variant"] {
   if !parsed.has(name) {
    let error=Failure(1,format!("Argument {name} was missing: Argument '{name}' is required"));
    usage.print_read_interval_error_usage(parsed,&error);return Err(error);
   }
  }
  library::check_header_arguments(parsed).inspect_err(|e|usage.print_read_interval_error_usage(parsed,e))?;
  withBoundVerbosity(bound.verbosity,||{
   let temp=checkedBoundTempPath(bound.temp.as_ref().map(GATKPath::asHtsPath),warnEnabled().then_some(TOOL))?;
   withCheckedTempPath(parsed,crate::gkl_bgzf::Level::Launcher,temp.as_deref(),|temp|{
    if bound.retries<0{return Err(exception("java.lang.IllegalArgumentException","maxRetries must be >= 0"));}
    for warning in &parsed.warnings{eprintln!("WARN  NamedArgumentDefinition - {warning}");}
    execute(parsed,bound,temp).inspect_err(|e|usage.print_read_interval_error_usage(parsed,e))
   })
  })
 })
}
pub fn run_os(args:&[impl AsRef<OsStr>])->ExitCode{crate::variant_walker::native::report(run_tool(args))}
