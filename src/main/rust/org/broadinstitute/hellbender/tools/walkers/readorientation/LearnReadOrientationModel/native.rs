//! LearnReadOrientationModel on the count archives emitted by CollectF1R2Counts.
#![allow(non_snake_case)]
#[path="archive.rs"]
pub(crate) mod archive;

use crate::{
    alt_site_record::AltSiteRecord, artifact_prior::{ArtifactPrior,COLUMNS},
    artifact_state::ArtifactState, f1r2_filter_constants::{DEFAULT_MAX_DEPTH,MIDDLE_INDEX,NUM_KMERS,REFERENCE_CONTEXT_SIZE},
    failure::{Failure,HtsResult}, get_sample_name_native::urlEncode,
    learn_read_orientation_model_engine_native::{getFlatPrior,LearnReadOrientationModelEngine,Singleton},
    nucleotide::Nucleotide, queryname_sam::{exception,run_cli}, read_orientation::ReadOrientation,
    table_reader_native::TableReader, variant_walker::native::user, variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::{metrics::{MetricHeader,MetricsFile},util::SequenceUtil};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec,ParsedArguments};
use rupicard_jdk::java::{lang::{double,integer::parseInt,j_str::JStr},util::hash_map::HashMap as JavaMap};
use std::{collections::{BTreeMap,HashMap},ffi::OsStr,fmt::Write,io::Cursor,path::Path,process::ExitCode};

const OPTIONS:&[Spec<'static>]=&[
    Spec::new("input","I",false,true).required(),
    Spec::new("output","O",false,false).required(),
    Spec::new("convergence-threshold","",false,false),
    Spec::new("num-em-iterations","",false,false),
    Spec::new("max-depth","",false,false),
    Spec::new("verbosity","verbosity",false,false),
    Spec::new("QUIET","",true,false),
    Spec::new("tmp-dir","",false,true),
    Spec::new("use-jdk-deflater","jdk-deflater",true,false),
    Spec::new("use-jdk-inflater","jdk-inflater",true,false),
];

type Histograms=HashMap<String,Vec<f64>>;
#[derive(Default)]
struct Sample {
    references:Histograms,
    singletons:Histograms,
    refFiles:usize,
    altFiles:usize,
    tableFiles:usize,
    records:HashMap<String,Vec<AltSiteRecord>>,
}

fn require(ok:bool,why:&str)->HtsResult<()> {
    if ok {Ok(())} else {Err(exception("java.lang.IllegalStateException",why))}
}
fn middle(context:&str)->Nucleotide { Nucleotide::decode(context.as_bytes()[MIDDLE_INDEX]) }
fn readMetricsFile(samples:&mut BTreeMap<String,Sample>,data:&[u8],reference:bool,kmers:&[String])->HtsResult<()> {
    let mut metrics=MetricsFile::<i32>::new();
    metrics.read(data).map_err(internal)?;
    let sample=match metrics.getHeaders().first(){
        Some(MetricHeader::String(h))=>h.getValue(),
        _=>None,
    }.ok_or_else(||user("Missing CollectF1R2Counts sample header"))?;
    let sample=samples.entry(sample.to_owned()).or_default();
    let (histograms,files)=if reference {
        (&mut sample.references,&mut sample.refFiles)
    } else {
        (&mut sample.singletons,&mut sample.altFiles)
    };
    let first=*files==0;
    *files+=1;
    if first {
        if reference {
            require(metrics.getAllHistograms().len()==NUM_KMERS,
                "The list of ref histograms need to include all kmers as enforced by CollectF1R2Counts")?;
        } else {
            require(metrics.getAllHistograms().len()==NUM_KMERS * 6,
                "The list of alt histograms missing some (kmer, alt allele, f1r2) triple")?;
        }
    }
    for h in metrics.getAllHistograms().iter().flatten() {
        let label=h.getValueLabel();
        if first {
            if reference { require(kmers.iter().any(|k|k==label),"a histogram contains an unsupported, non-kmer header")?; }
            require(!histograms.contains_key(label),"Duplicate histogram header")?;
        } else {
            require(histograms.contains_key(label),&format!("Missing histogram header for: {label}"))?;
        }
        // Index positive bins by their actual depth. A nonpositive collector
        // cap produces a single bin outside the EM range. It still contributes
        // to getSumOfValues() and must not hide missing columns in the other
        // histogram when the archive presents the reference histogram first.
        let bins=histograms.entry(label.to_owned()).or_insert_with(||vec![0.0]);
        for (i,b) in h.values().enumerate() {
            let n=b.getValue();
            let depth=(*b.getId()).max(0) as usize;
            require(depth<=bins.len() && (depth==i+1 || (depth==0 && i==0)) && n.is_finite() && n>=0.,"Invalid F1R2 histogram bin")?;
            if depth==bins.len() {bins.push(n)} else {bins[depth]+=n}
        }
    }
    Ok(())
}

fn gatherAltSiteRecords(samples:&mut BTreeMap<String,Sample>,name:&str,data:Vec<u8>)->HtsResult<()> {
    let mut reader=TableReader::fromReader(Path::new(name),Box::new(Cursor::new(data)))?;
    let records=reader.toList(|line|{
        let context=line.get("context")?.to_owned();
        let number=|key|->HtsResult<i32>{
            let value=line.get(key)?;
            parseInt(&JStr::from(value)).map_err(|_|exception("java.lang.NumberFormatException",
                format!("For input string: \"{value}\"")))
        };
        let a=number("ref_count")?;
        let b=number("alt_count")?;
        let c=number("ref_f1r2")?;
        let d=number("alt_f1r2")?;
        let _=number("depth")?;
        let alt=line.get("alt")?;
        let alt=Nucleotide::STANDARD_BASES.into_iter().find(|x|x.encodeAsString()==alt)
            .ok_or_else(||exception("java.lang.IllegalArgumentException","Expected A, C, G or T"))?;
        AltSiteRecord::new(context,a,b,c,d,alt)
    })?;
    let sample=reader.getMetadata("SAMPLE").ok_or_else(||user("Missing SAMPLE in alt table"))?;
    let sample=samples.entry(sample.to_owned()).or_default();
    sample.tableFiles+=1;
    for r in records {
        sample.records.entry(r.getReferenceContext().to_owned()).or_default().push(r);
    }
    Ok(())
}

fn combineRefHistogramWithRC(h:&Histograms,left:&str,right:&str)->HtsResult<Vec<f64>> {
    let a=h.get(left).ok_or_else(||user(format!("Missing histogram header for: {left}")))?;
    let b=h.get(right).ok_or_else(||user(format!("Missing histogram header for: {right}")))?;
    require(a.len()==b.len(),"Inconsistent F1R2 histogram depths")?;
    Ok(a.iter().zip(b).map(|(l,r)|l+r).collect())
}

fn combineAltDepthOneHistogramWithRC(h:&Histograms,k:&str,rc:&str)->HtsResult<Vec<Singleton>> {
    if h.is_empty(){return Ok(Vec::new())}
    let mut result=Vec::with_capacity(6);
    for alt in Nucleotide::STANDARD_BASES {
        if alt==middle(k){continue}
        for orientation in ReadOrientation::values(){
            let left=format!("{k}_{}_{orientation:?}",alt.encodeAsString());
            let right=format!("{rc}_{}_{:?}",alt.complement().encodeAsString(),orientation.getOtherOrientation());
            result.push(Singleton{alt,orientation,bins:combineRefHistogramWithRC(h,&left,&right)?});
        }
    }
    Ok(result)
}

fn mergeDesignMatrices(sample:&mut Sample,k:&str,rc:&str)->HtsResult<Vec<AltSiteRecord>> {
    let mut records=sample.records.remove(k).unwrap_or_default();
    if let Some(other)=sample.records.remove(rc) {
        for record in other {records.push(record.getReverseComplementOfRecord()?);}
    }
    Ok(records)
}

fn writeArtifactPriors(sample:&str,priors:impl Iterator<Item=ArtifactPrior>)->String {
    let mut out=format!("#<METADATA>SAMPLE={sample}\n{}\n",COLUMNS.join("\t"));
    for row in priors {
        let context=row.getReferenceContext();
        write!(&mut out,"{context}\t{}",SequenceUtil::reverseComplement(context)).unwrap();
        for &p in row.getPi() {
            out.push('\t');
            out.push_str(&double::toString(p));
        }
        writeln!(&mut out,"\t{}\t{}",row.getNumExamples(),row.getNumAltExamples()).unwrap();
    }
    out
}

fn fit(engine:&mut LearnReadOrientationModelEngine, name:&str, sample:&mut Sample, kmers:&[String])->HtsResult<String> {
    let mut priors=HashMap::new();
    for k in kmers {
        let rc=SequenceUtil::reverseComplement(k);
        let (k,rc)=if k<&rc {(k,&rc)} else {(&rc,k)};
        if priors.contains_key(k){continue}
        let reference=combineRefHistogramWithRC(&sample.references,k,rc)?;
        let bins=combineAltDepthOneHistogramWithRC(&sample.singletons,k,rc)?;
        let records=mergeDesignMatrices(sample,k,rc)?;
        let prior=if reference.iter().all(|&x|x==0.) || records.is_empty() {
            ArtifactPrior::new(k.clone(),getFlatPrior(middle(k))?,0,0)
        } else {
            engine.learnPriorForArtifactStates(k,&reference,&bins,&records)?
        };
        let rev=ArtifactState::getStates().map(|s| prior.pi[s.getRevCompState().ordinal()]);
        priors.insert(rc.clone(),ArtifactPrior::new(rc.clone(),rev,prior.numExamples,prior.numAltExamples));
        priors.insert(k.clone(),prior);
    }
    // Populate the same presized Java map in SequenceUtil encounter order.
    let mut order=JavaMap::<JStr,usize>::withCapacity(NUM_KMERS as i32)
        .map_err(|_|internal("Invalid context map capacity"))?;
    for (i,k) in kmers.iter().enumerate() {
        order.put(JStr::from(k.as_str()),i).map_err(|_|internal("Cannot preserve Java context map order"))?;
    }
    let order=order.values().map_err(|_|internal("Cannot enumerate Java context map"))?;
    Ok(writeArtifactPriors(name,order.map(|&i|priors.remove(&kmers[i]).unwrap())))
}

fn doWork(args:&ParsedArguments<'_>)->HtsResult<()> {
    let bad=|key:&str,kind:&str,raw:&str|Failure(1,
        format!("Argument {key} has a bad value: {raw}. Failure constructing '{kind}' from the string '{raw}'."));
    let integer=|key:&str,default:i32|->HtsResult<i32>{
        args.get(key).map(|v|parseInt(&JStr::from(v)).map_err(|_|bad(key,"Integer",v))).unwrap_or(Ok(default))
    };
    let threshold=args.get("convergence-threshold").map(|v|double::parseDouble(&JStr::from(v))
        .map_err(|_|bad("convergence-threshold","Double",v))).unwrap_or(Ok(1e-4))?;
    let iterations=integer("num-em-iterations",20)?;
    let depth=integer("max-depth",DEFAULT_MAX_DEPTH)?;
    let output=args.get("output").unwrap();
    if !output.ends_with(".tar.gz"){
        let abs=std::path::absolute(output).map_err(internal)?;
        return Err(user(format!("Couldn't write file {} because Output file must end in .tar.gz",abs.display())));
    }
    #[cfg(target_arch="x86_64")]
    let log:fn(f64)->f64=|x|rupicard_jdk::java::lang::math::log_with_reciprocal(x,crate::math_utils_native::reciprocalEstimate);
    #[cfg(not(target_arch="x86_64"))]
    let log:fn(f64)->f64=return Err(Failure(69,"Java 17 x86 logarithm is unavailable on this CPU.".into()));
    let mut engine=LearnReadOrientationModelEngine::new(depth,iterations,threshold,log)?;
    let kmers=SequenceUtil::generateAllKmers(REFERENCE_CONTEXT_SIZE as i32).map_err(internal)?
        .into_iter().map(String::from_utf8).collect::<Result<Vec<_>,_>>().map_err(internal)?;
    let mut samples=BTreeMap::new();
    for input in args.values("input") {
        for (name,bytes) in archive::extractTarGz(input)? {
            if name.ends_with(".ref_histogram"){readMetricsFile(&mut samples,&bytes,true,&kmers)?;}
            else if name.ends_with(".alt_histogram"){readMetricsFile(&mut samples,&bytes,false,&kmers)?;}
            else if name.ends_with(".alt_table"){gatherAltSiteRecords(&mut samples,&name,bytes)?;}
        }
    }
    let alt=samples.values().any(|x|x.altFiles!=0);
    require(!alt || samples.values().all(|s|(s.refFiles>0)==(s.altFiles>0)),
        "ref and alt histograms must have same samples")?;
    require(!alt || samples.values().all(|s|s.refFiles==s.altFiles),
        "Each sample must have the same number of alt and ref histograms")?;
    let mut tables=Vec::new();
    for (name,sample) in &mut samples {
        if sample.tableFiles==0 {continue}
        if name.contains(['\n','\r','"','\t','\\']) {
            return Err(Failure(69,"Quoted sample names are not supported for artifact priors.".into()));
        }
        tables.push((format!("{}.orientation_priors",urlEncode(name)),fit(&mut engine,name,sample,&kmers)?));
    }
    archive::writeTarGz(Path::new(output),&tables)?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args:&[impl AsRef<OsStr>])->ExitCode {
    run_cli(args,OPTIONS,doWork)
}
