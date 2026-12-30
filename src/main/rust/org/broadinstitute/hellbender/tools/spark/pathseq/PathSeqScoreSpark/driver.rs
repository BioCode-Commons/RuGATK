use super::{input::{self,Input},metrics,options::{self,Options},reduction};
use crate::{failure::{Failure,HtsResult},gatk_spark_tool::GATKSparkTool,
    ps_scorer::{self,TaxScores},ps_taxonomy_database::PSTaxonomyDatabase,
    reads_spark_sink::{PreparedReadSource,ReadsSparkSink},spark_command_line_program::SparkCommandLineProgram,
    user_exception::UserException};
use ruhtsjdk::htsjdk::samtools::{SAMRecord,SortOrder};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::lang::{integer::parseInt,j_str::JStr};
use std::{cell::RefCell,sync::Arc};

fn warn(owner:&str,message:&str) {
    if crate::logging_utils::warnEnabled(){eprintln!("WARN  {owner} - {message}");}
}
pub(super) fn taskFailure(error:Failure)->Failure {
    let detail=if error.0==2 {
        let class=if error.1.starts_with("Bad input: "){"org.broadinstitute.hellbender.exceptions.UserException$BadInput"}
            else{"org.broadinstitute.hellbender.exceptions.UserException"};
        format!("{class}: {}",error.1)
    } else {error.1};
    Failure(3,format!("org.apache.spark.SparkException: Job aborted due to stage failure: {detail}"))
}
fn takeParallelism<'a>(properties:&mut Vec<(&'a str,&'a str)>)->Option<&'a str> {
    let raw=properties.iter().rev().find(|(key,_)|*key=="spark.default.parallelism").map(|(_,value)|*value);
    properties.retain(|(key,_)|*key!="spark.default.parallelism");
    raw
}
fn scorePartitions(raw:Option<&str>,default:usize)->HtsResult<usize> {
    let Some(raw)=raw else {return Ok(default)};
    let value=parseInt(&JStr::from(raw)).map_err(|_|Failure(3,format!(
        "java.lang.NumberFormatException: Illegal value for config key spark.default.parallelism: For input string: \"{raw}\"\nCaused by: java.lang.NumberFormatException: For input string: \"{raw}\"")))?;
    if value<0 {
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: requirement failed: Number of partitions ({value}) cannot be negative.")));
    }
    Ok(value as usize)
}
struct Inputs {paired:Option<Input>,unpaired:Option<Input>}
struct Evaluated {reads:Vec<SAMRecord>,sizes:Vec<usize>,scores:Vec<TaxScores>}
impl Inputs {
    fn evaluate(&mut self,database:&PSTaxonomyDatabase,options:&Options,compute:bool,divide:bool)->HtsResult<Evaluated> {
        let mut result=Evaluated{reads:Vec::new(),sizes:Vec::new(),scores:Vec::new()};
        for (paired,input) in [(true,&mut self.paired),(false,&mut self.unpaired)] {
            let Some(input)=input else {continue};
            for partition in input.load()? {
                let groups=if paired {
                    ps_scorer::groupPairedReadsPartition(partition.into_iter().map(Ok),options.estimate)?
                } else {partition.into_iter().map(|read|vec![read]).collect()};
                let mut hits=Vec::with_capacity(groups.len());let before=result.reads.len();
                for mut group in groups {
                    hits.push(ps_scorer::mapGroupedReadsToTax(&mut group,database,options.identity,options.margin,&mut |m|warn("PSUtils",m))?);
                    result.reads.extend(group);
                }
                result.sizes.push(result.reads.len()-before);
                if compute {result.scores.push(ps_scorer::computeTaxScores(&hits,database,divide,&mut |m|warn("PSScorer",m))?);}
            }
        }
        Ok(result)
    }
}
pub(super) fn run(args:&ParsedArguments<'_>,options:Options)->HtsResult<()> {
    let _inflater=rupicard_core::helpers::hts_records::native_inflater(args.get("use-jdk-inflater")==Some("true"))
        .map_err(|e|Failure(3,e.to_string()))?;
    let program=SparkCommandLineProgram::new(super::TOOL,args);
    program.doWorkWithHeaderOnlyProperties(args,|properties| {
        let mask=crate::reads_spark_sink::takeUMask(properties)?;
        let parallelism=takeParallelism(properties);
        Ok((mask,parallelism))
    },|context,(mask,parallelism)| {
        let _inherited=GATKSparkTool::initializeReferenceInputs(context,args,options.reference.as_ref(),&options.inputs,options.policy)?;
        if !options.inputs.is_empty() {return Err(UserException::BadInput("Please use --paired-input or --unpaired-input instead of --input"));}
        let mut warn_input=|message:&str|warn(super::TOOL,message);
        let paired=input::open(options::string(args,"paired-input"),options.policy,context,options.split,
            args.get("use-nio")==Some("true"),options.reducers,&mut warn_input)?;
        let unpaired=input::open(options::string(args,"unpaired-input"),options.policy,context,options.split,
            args.get("use-nio")==Some("true"),options.reducers,&mut warn_input)?;
        if paired.as_ref().is_some_and(|input|input.header.getSortOrder()!=SortOrder::queryname) {
            return Err(UserException::BadInput("Paired input BAM must be sorted by queryname"));
        }
        let header=Arc::new(super::joinBamHeaders(
            paired.as_ref().map(|input|input.header.tryClone().map_err(|e|Failure(3,e.to_string()))).transpose()?,
            unpaired.as_ref().map(|input|input.header.tryClone().map_err(|e|Failure(3,e.to_string()))).transpose()?,
        )?);
        let count=paired.iter().chain(unpaired.iter()).map(Input::partition_count).sum::<usize>();
        let recommended=paired.iter().chain(unpaired.iter()).fold(0i32,|sum,input|sum.wrapping_add(input.recommended));
        let source_rdds=paired.iter().chain(unpaired.iter()).map(|input|input.rdds).sum::<u32>();
        let group_rdds=u32::from(paired.is_some())+u32::from(unpaired.is_some())+u32::from(paired.is_some()&&unpaired.is_some());
        let mut inputs=Inputs{paired,unpaired};
        let null_path=||Failure(3,"java.lang.IllegalArgumentException: Null object is not allowed here.".into());
        let database=ps_scorer::readTaxonomyDatabase(options::string(args,"taxonomy-file").ok_or_else(null_path)?)?;
        if context.javaSerializer {
            return Err(Failure(3,"java.io.NotSerializableException: org.broadinstitute.hellbender.tools.spark.pathseq.PSTaxonomyDatabase".into()));
        }
        if let Some(path)=options::string(args,"score-warnings") {
            ps_scorer::writeMissingReferenceAccessions(path,Some(&header),&database,&mut |m|warn("PSScorer",m))?;
        }
        let divide=args.get("divide-by-genome-length")==Some("true");
        let score_partitions=scorePartitions(parallelism,count)?;
        let mut scores=if score_partitions==0 {
            // Original collect() on a zero-partition ShuffledRDD submits no
            // map tasks, including for nonempty source files. Later metrics
            // and alignment actions still evaluate their original lineages.
            TaxScores::new()
        } else {
            let evaluated=inputs.evaluate(&database,&options,true,divide).map_err(taskFailure)?;
            drop(evaluated.reads);drop(evaluated.sizes);
            reduction::collect(evaluated.scores,score_partitions).map_err(taskFailure)?
        };
        ps_scorer::computeNormalizedScores(&mut scores,&database.tree,args.get("not-normalized-by-kingdom")==Some("true"))?;
        ps_scorer::writeScoresFile(&scores,&database.tree,options::string(args,"scores-output").ok_or_else(null_path)?)?;
        if let Some(path)=options::string(args,"score-metrics") {
            let file=metrics::file(args)?;
            // The original logger launches count(), then filtered count(). Its
            // close() writes null boxed counts if either action fails.
            let counts:HtsResult<(i64,i64)>=(|| {
                let first=inputs.evaluate(&database,&options,false,divide).map_err(taskFailure)?;
                let total=metrics::count(&first.reads,false)?;
                drop(first);
                let second=inputs.evaluate(&database,&options,false,divide).map_err(taskFailure)?;
                Ok((total,metrics::count(&second.reads,true)?))
            })();
            let closed=metrics::close(file,path,counts.as_ref().ok().copied());
            counts?;closed?;
        }
        if let Some(output)=options::string(args,"output") {
            let settings=crate::reads_spark_sink::validateOutput(args,mask)?;
            let reducers=if recommended>0 {recommended as usize}else{count};
            let ordered=matches!(header.getSortOrder(),SortOrder::coordinate|SortOrder::queryname);
            // RangePartitioner sketches a keys projection one RDD after the
            // SAMRecord pair RDD. Both reservoir and imbalanced resampling
            // seeds use this projection ID (the latter negates it).
            let rdd_id=source_rdds+group_rdds+7+u32::from(options::string(args,"score-metrics").is_some());
            let sort_header=header.clone();
            let inputs=RefCell::new(&mut inputs);
            ReadsSparkSink::writePreparedSource(args,header,settings,output,
                PreparedReadSource{reducers},|| {
                    if sort_header.getSortOrder()==SortOrder::duplicate {
                        return Err(UserException::new("The sort order \"duplicate\" is not supported in Spark."));
                    }
                    if ordered&&reducers>1 {
                        let _sample=inputs.borrow_mut().evaluate(&database,&options,false,divide).map_err(taskFailure)?;
                    }
                    Ok(())
                },|| {
                    let mut evaluated=inputs.borrow_mut().evaluate(&database,&options,false,divide).map_err(taskFailure)?;
                    let sizes=ReadsSparkSink::sortPartitionedReads(&mut evaluated.reads,&evaluated.sizes,&sort_header,reducers,rdd_id)?;
                    // ReadsSparkSink sorts SAMRecord keys only. Unlike
                    // sortReadsAccordingToHeader, it does not transfer query
                    // groups between output partitions after range sorting.
                    Ok((evaluated.reads,sizes))
                })?;
        }
        Ok(())
    })
}
