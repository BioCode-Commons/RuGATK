//! GeneExpressionEvaluation.java. Feature aggregation and strand-aware fragment counts.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    failure::{Failure,HtsResult},
    feature_walker::FeatureWalker,
    queryname_sam::{exception,run_cli_with_temp,sam_error},
    read_walker_native::{library,sam::traverse_with_mapping_quality,setReadTraversalBounds,ARGS},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath,IOPath},
    samtools::{util::Locatable,AlignmentBlock,SAMFileHeader,SAMRecord,SAMUtils,TextCigarCodec},
    variant::vcf::VCFCodec,
    tribble::{FeatureCodec,bed::BEDCodec,annotation::Strand,gff::{Gff3BaseData,Gff3Codec,Gff3Feature},AbstractFeatureReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec,ParsedArguments,
};
use rupicard_jdk::java::lang::{double,math};
use std::{
    collections::HashMap,ffi::OsStr,fs::File,io::{BufWriter,Write},path::Path,process::ExitCode,
};

const DEFAULT_FILTERS:&[&str] = &[
    "ValidAlignmentStartReadFilter", "ValidAlignmentEndReadFilter",
    "AlignmentAgreesWithHeaderReadFilter", "MatchingBasesAndQualsReadFilter",
    "ReadLengthEqualsCigarLengthReadFilter", "SeqIsStoredReadFilter", "MappedReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter", "NotDuplicateReadFilter",
    "MappingQualityReadFilter",
];

#[track_caller]
fn gatk(message:impl std::fmt::Display) -> Failure {
    exception("org.broadinstitute.hellbender.exceptions.GATKException",message)
}

#[derive(Clone,Copy)]
struct ReadStrands {
    r1TranscriptionStrand:bool,
    r2TranscriptionStrand:bool,
}

impl ReadStrands {
    fn isSense(self,first:bool,reverse:bool,feature:&Gff3BaseData)->bool {
        let transcribed = if first {self.r1TranscriptionStrand} else {self.r2TranscriptionStrand};
        (transcribed == reverse) == (feature.getStrand() == Strand::NEGATIVE)
    }
}

#[derive(Default)]
struct Coverage {
    sense_count:f64,
    antisense_count:f64,
}

type Interval = (i32,i32);
type AlignmentFields<'a> = Option<(Option<i32>,Option<&'a str>,Option<i32>)>;

fn getMergedIntervals(intervals:&mut Vec<Interval>) {
    intervals.sort_unstable();
    let mut n = 0;
    for i in 0..intervals.len() {
        let (a,b) = intervals[i];
        if n != 0 && a <= intervals[n-1].1.saturating_add(1) {
            intervals[n-1].1 = b.max(intervals[n-1].1);
        } else {
            intervals[n] = (a,b);
            n += 1;
        }
    }
    intervals.truncate(n);
}

struct Segment {
    start:i32,
    end:i32,
    group:usize,
    maxEnd:i32,
}

#[derive(Default)]
struct Scratch {
    alignments:Vec<Interval>,
    hits:Vec<(usize,i32)>,
    weights:Vec<(usize,f64)>,
}

struct GeneExpressionEvaluation {
    sampleName:String,
    featureLabelKey:&'static str,
    readStrands:ReadStrands,
    equalOverlap:bool,
    equalMap:bool,
    unspliced:bool,
    minimumMappingQuality:i32,
    featureCounts:Vec<(Gff3BaseData,Coverage)>,
    featureOverlapDetector:HashMap<String,Vec<Segment>>,
    scratch:Scratch,
}

fn shrinkBaseData(data:&Gff3BaseData,key:&str)->HtsResult<Gff3BaseData> {
    Gff3BaseData::new(data.getContig().unwrap_or_default(), data.getSource(), data.getType(),
        data.getStart(),data.getEnd(),data.getScore(),data.getStrand(),data.getPhase(),
        data.getAttributes().iter().filter(|(k,_)| k == key).cloned()).map_err(user)
}

fn types<'a>(args:&'a ParsedArguments<'_>,key:&str,fallback:&'a str)->Vec<&'a str> {
    let vals = args.values(key);
    if vals.is_empty() {vec![fallback]} else {vals.iter().map(String::as_str).collect()}
}

impl GeneExpressionEvaluation {
    fn onTraversalStart(args:&ParsedArguments<'_>,header:&SAMFileHeader,min:i32)->HtsResult<Self> {
        let file = args.get("gff-file").unwrap();
        let spec = HtsPath::new(file).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",spec.getURI())));
        }
        let codec = Gff3Codec::new();
        if !codec.canDecode(file) {
            let kind = if VCFCodec::new().canDecode(file) {"VariantContext"}
                else if BEDCodec::new().canDecode(file) {"BEDFeature"}
                else {return Err(user(format!("Couldn't detect file type for file {}",spec.getURI())));};
            return Err(user(format!("File {} is of the wrong type. It should contain Features of type Gff3Feature, but instead contains Features of type(s): [{kind}]",spec.getURI())));
        }
        let error = || gatk(format!("Error initializing feature reader for path {file}"));
        // TabixFeatureReader in HTSJDK only accepts AsciiFeatureCodec. Its
        // Gff3Codec implements FeatureCodec, so a tabix-indexed GFF is rejected.
        if Path::new(&format!("{}.tbi",path.display())).is_file() {
            return Err(error());
        }
        let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(file,codec,false)
            .map_err(|_|error())?;
        let indexed = reader.isQueryable().map_err(user)?;
        let tag = args.tags("gff-file").first().and_then(Option::as_deref)
            .and_then(|x|x.split(',').next());
        crate::required_interval_argument_collection::checkIndex(file,tag,indexed)?;
        let output = std::path::absolute(args.get("output").unwrap()).map_err(user)?;
        let parent = if output.exists() { &output } else { output.parent().unwrap_or(&output) };
        if parent.metadata().map_or(true,|info| info.permissions().readonly()) {
            return Err(user(format!("Couldn't write file {} because  is not writable",output.display())));
        }
        let mut sample = None;
        for rg in header.getReadGroups() {
            if sample.is_some() && sample != rg.getSample() {
                return Err(gatk("Cannot run GeneExpressionEvaluation on multi-sample bam."));
            }
            sample = rg.getSample();
        }
        let strands = args.get("read-strands").unwrap_or("FORWARD_REVERSE");
        let mut tool = Self {
            sampleName:sample.unwrap_or("null").to_owned(),
            featureLabelKey:if args.get("feature-label-key")==Some("ID") {"ID"} else {"Name"},
            readStrands:ReadStrands { r1TranscriptionStrand:strands.starts_with("FORWARD"),
                r2TranscriptionStrand:strands.ends_with("FORWARD") },
            equalOverlap:args.get("multi-overlap-method")==Some("EQUAL"),
            equalMap:args.get("multi-map-method")==Some("EQUAL"),
            unspliced:args.get("unspliced")==Some("true"),
            minimumMappingQuality:min,
            featureCounts:Vec::new(),featureOverlapDetector:HashMap::new(),scratch:Scratch::default(),
        };
        let dict = FeatureWalker::getBestAvailableSequenceDictionary(args)?
            .unwrap_or_else(||header.getSequenceDictionary().clone());
        let (regions,_) = setReadTraversalBounds(args,&dict)?;
        let groupingType = types(args,"grouping-type","gene");
        let overlapType = types(args,"overlap-type","exon");
        let mut seen = HashMap::new();
        if !indexed {
            return Err(user(format!("Input {file} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
        }
        let mut load = |contig:&str,start:i32,end:i32| -> HtsResult<()> {
            // FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES. Retain only
            // grouping features inside the requested interval.
            let iter = reader.query(contig,start,end.saturating_add(1000)).map_err(user)?;
            for feature in iter {
                let feature = feature.map_err(user)?;
                if feature.getStart()>end || !groupingType.contains(&feature.getType()) {continue;}
                let data = shrinkBaseData(feature.getBaseData(),tool.featureLabelKey)?;
                let group = tool.addGroupingFeature(data,&mut seen)?;
                for child in feature.getDescendents() {
                    if overlapType.contains(&child.getType()) {
                        tool.featureOverlapDetector.entry(child.getContig().unwrap_or_default().to_owned())
                            .or_default().push(Segment { start:child.getStart(), end:child.getEnd(), group, maxEnd:0 });
                    }
                }
            }
            Ok(())
        };
        if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
            for seq in dict.getSequences() {
                load(seq.getSequenceName().unwrap_or_default(),1,seq.getSequenceLength())?;
            }
        } else {
            for r in regions {
                let seq = dict.getSequenceByIndex(r.referenceIndex).unwrap();
                load(seq.getSequenceName().unwrap_or_default(),r.start,r.end)?;
            }
        }
        reader.close().map_err(user)?;
        // The union per feature is independent of the alignment interval.
        // Coalesce it once before indexing to avoid double counting shared exons.
        for segments in tool.featureOverlapDetector.values_mut() {
            segments.sort_unstable_by_key(|s|(s.group,s.start,s.end));
            segments.dedup_by(|later,prev| {
                if prev.group==later.group && later.start<=prev.end.saturating_add(1) {
                    prev.end=prev.end.max(later.end);
                    true
                } else {false}
            });
            segments.sort_unstable_by_key(|s|(s.start,s.end,s.group));
            let mut maxEnd = 0;
            for segment in segments {
                maxEnd = maxEnd.max(segment.end);
                segment.maxEnd = maxEnd;
            }
        }
        Ok(tool)
    }

    fn addGroupingFeature(&mut self,data:Gff3BaseData,seen:&mut HashMap<Gff3BaseData,usize>)->HtsResult<usize> {
        if data.getAttribute(self.featureLabelKey).is_empty() {
            return Err(user(format!("no geneid field {} found in feature at {}:{}-{}",
                self.featureLabelKey.to_ascii_uppercase(),data.getContig().unwrap_or_default(),
                data.getStart(),data.getEnd())));
        }
        if let Some(&index) = seen.get(&data) {return Ok(index);}
        let index = self.featureCounts.len();
        seen.insert(data.clone(),index);
        self.featureCounts.push((data,Coverage::default()));
        Ok(index)
    }

    fn inGoodPair(&self,read:&SAMRecord,fields:AlignmentFields)->HtsResult<bool> {
        if !read.getReadPairedFlag() {
            return Err(exception("java.lang.IllegalStateException","Cannot get mate information for an unpaired read"));
        }
        let flags = read.getFlags();
        if flags&0x0a != 2 || read.getMateAlignmentStart()==0 || read.getMateReferenceName()=="*"
            || read.getReferenceName()!=read.getMateReferenceName() {return Ok(false);}
        let same = self.readStrands.r1TranscriptionStrand==self.readStrands.r2TranscriptionStrand;
        if same!=(read.getReadNegativeStrandFlag()==(flags & 0x20 != 0)) {return Ok(false);}
        let mq = match fields {
            Some((mq,_,_)) => mq,
            None => read.getIntegerAttribute("MQ").map_err(|e|exception(e.className(),e))?,
        }
            .ok_or_else(||gatk("Mate quality must be included.  Consider running FixMateInformation."))?;
        Ok(mq>=self.minimumMappingQuality)
    }

    fn getAlignmentIntervals(&mut self,read:&SAMRecord,good:bool,fields:AlignmentFields)->HtsResult<()> {
        let v = &mut self.scratch.alignments;
        v.clear();
        if self.unspliced {
            if !read.getReadUnmappedFlag() {
                let start = read.getAlignmentStart();
                v.push(if good {
                    let left = start.min(read.getMateAlignmentStart());
                    (left,left.wrapping_add(read.getInferredInsertSize().wrapping_abs()).wrapping_sub(1))
                } else {(start,read.getAlignmentEnd().map_err(sam_error)?)});
            }
        } else {
            let interval = |b:&AlignmentBlock| {
                let start = b.getReferenceStart();
                (start,start+b.getLength()-1)
            };
            v.extend(read.getAlignmentBlocks().map_err(sam_error)?.iter().map(interval));
            if good {
                let text = match fields {
                    Some((_,mc,_)) => mc,
                    None => read.getStringAttribute("MC").map_err(|e|exception(e.className(),e))?,
                }
                    .ok_or_else(||gatk("Mate cigar must be present if using spliced reads"))?;
                let cigar = TextCigarCodec::decode(text).map_err(|e|exception("java.lang.IllegalArgumentException",e))?;
                let mate = SAMUtils::getAlignmentBlocks(&cigar,read.getMateAlignmentStart(),"mate cigar");
                v.extend(mate.iter().map(interval));
            }
            getMergedIntervals(v);
        }
        Ok(())
    }

    fn getWeights(&mut self,contig:&str) {
        let Scratch {alignments,hits,weights} = &mut self.scratch;
        weights.clear();
        let Some(segments) = self.featureOverlapDetector.get(contig) else {return;};
        let mut totalCoveredBases = 0;
        let mut summedUnNormalizedWeights = 0.0;
        let basesOnReference = alignments.iter().map(|&(a,b)| b-a+1).sum::<i32>() as f64;
        for &(a,b) in alignments.iter() {
            hits.clear();
            let first = segments.partition_point(|s| s.maxEnd<a);
            let mut next = a;
            for seg in segments[first..].iter().take_while(|s| s.start<=b) {
                if seg.end<a {continue;}
                let left = seg.start.max(a);
                let right = seg.end.min(b);
                let n = right-left+1;
                if let Some(hit) = hits.iter_mut().find(|h| h.0==seg.group) {
                    hit.1 += n;
                } else {
                    hits.push((seg.group,n));
                }
                if right>=next {
                    totalCoveredBases += right-next.max(left)+1;
                    next = right.saturating_add(1);
                }
            }
            for &(group,n) in hits.iter() {
                let w = n as f64/basesOnReference;
                if let Some(old) = weights.iter_mut().find(|w| w.0==group) {
                    old.1 += w;
                } else {
                    weights.push((group,w));
                }
                summedUnNormalizedWeights += w;
            }
        }
        if self.equalOverlap {
            let weight = 1.0 / weights.len() as f64;
            for w in weights {w.1 = weight;}
        } else {
            summedUnNormalizedWeights += 1.0 - totalCoveredBases as f64 / basesOnReference;
            let normalizationFactor = 1.0 / summedUnNormalizedWeights;
            for w in weights {w.1 *= normalizationFactor;}
        }
    }

    fn apply(&mut self,read:&SAMRecord)->HtsResult<()> {
        let first = read.getReadPairedFlag() && read.getFlags() & 64 != 0;
        let fields = read.pending_alignment_fields();
        let good = self.inGoodPair(read,fields)?;
        if !first && good {return Ok(());}
        self.getAlignmentIntervals(read,good,fields)?;
        let nHits = match fields {
            Some((_,_,nh)) => nh,
            None => read.getIntegerAttribute("NH").map_err(|e|exception(e.className(),e))?,
        }.unwrap_or(1);
        if nHits<1 {return Err(gatk(format!("nHits = {nHits}, cannot be less than 1")));}
        if nHits!=1 && !self.equalMap {return Ok(());}
        self.getWeights(read.getReferenceName());
        for &(group,weight) in &self.scratch.weights {
            let (data,cov) = &mut self.featureCounts[group];
            let count = if nHits==1 {weight} else {weight / nHits as f64};
            if self.readStrands.isSense(first,read.getReadNegativeStrandFlag(),data) {
                cov.sense_count += count;
            } else {
                cov.antisense_count += count;
            }
        }
        Ok(())
    }

    fn onTraversalSuccess(&self,args:&ParsedArguments<'_>)->HtsResult<()> {
        let mut out = BufWriter::new(File::create(args.get("output").unwrap()).map_err(user)?);
        for (i,input) in args.values("input").iter().enumerate() {
            writeln!(out,"#<METADATA>input_bam_{i}={input}").map_err(user)?;
        }
        let annotation = args.get("gff-file").unwrap();
        let spec = HtsPath::new(annotation).map_err(user)?;
        let path = std::env::current_dir().map_err(user)?.join(spec.toPath().map_err(user)?);
        write!(out,"#<METADATA>annotation_file=").map_err(user)?;
        if let Some(tag) = args.tags("gff-file").first().and_then(Option::as_deref) {
            write!(out,"{}:",tag.split(',').next().unwrap_or_default()).map_err(user)?;
        }
        writeln!(out,"{}",path.display()).map_err(user)?;
        writeln!(out,"gene_label\tcontig\tstart\tstop\tstrand\tsense_antisense\t{}_counts",self.sampleName)
            .map_err(user)?;
        for (data,cov) in &self.featureCounts {
            let name = &data.getAttribute(self.featureLabelKey)[0];
            for (sense,count) in [("sense",cov.sense_count),("antisense",cov.antisense_count)] {
                if sense=="antisense" && data.getStrand()==Strand::NONE {break;}
                // MathUtils.roundToNDecimalPlaces adds one ULP before Math.round.
                let rounded = math::round_f64(count.next_up() * 100.0) as f64 / 100.0;
                writeln!(out,"{}\t{}\t{}\t{}\t{}\t{}\t{}", name, data.getContig().unwrap_or_default(),
                    data.getStart(),data.getEnd(),data.getStrand().encode(),sense,double::toString(rounded))
                    .map_err(user)?;
            }
        }
        out.flush().map_err(user)
    }
}

fn execute(args:&ParsedArguments<'_>)->HtsResult<()> {
    for (key,class,choices) in [
        ("feature-label-key","FeatureLabelType","NAME, ID"),
        ("read-strands","ReadStrands","FORWARD_FORWARD, FORWARD_REVERSE, REVERSE_FORWARD, REVERSE_REVERSE"),
        ("multi-overlap-method","MultiOverlapMethod","EQUAL, PROPORTIONAL"),
        ("multi-map-method","MultiMapMethod","IGNORE, EQUAL"),
    ] {
        if let Some(raw) = args.get(key) {
            if !choices.split(", ").any(|x|x==raw) {
                return Err(Failure(1,format!("Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for {class}. Allowed values are Possible values: {{{choices}}} ")));
            }
        }
    }
    let mut min = integer(args,"minimum-mapping-quality",10)?;
    if args.get("multi-map-method")==Some("EQUAL") {min = 0;}
    if args.values("disable-read-filter").iter().any(|x|x=="MappingQualityReadFilter") {
        crate::read_walker_native::filter_options::native::warning(
            "Values were supplied for (MappingQualityReadFilter) that is also disabled");
    }
    let mut state = None;
    traverse_with_mapping_quality(args,DEFAULT_FILTERS,
        |header| GeneExpressionEvaluation::onTraversalStart(args,header,min).map(Some),
        |_| Ok(()),
        |tool,read| tool.as_mut().unwrap().apply(&read),
        |tool| {state = tool.take();Ok(())},Some(min))?;
    state.unwrap().onTraversalSuccess(args)
}

pub fn run_os(args:&[impl AsRef<OsStr>])->ExitCode {
    let mut specs = ARGS.to_vec();
    for spec in &mut specs {
        if spec.name=="output" {spec.required=true;}
    }
    specs.extend([
        Spec::new("gff-file","G",false,false).required().taggable(),
        Spec::new("grouping-type","",false,true),
        Spec::new("overlap-type","",false,true),
        Spec::new("feature-label-key","",false,false),
        Spec::new("read-strands","",false,false),
        Spec::new("multi-overlap-method","",false,false),
        Spec::new("multi-map-method","",false,false),
        Spec::new("unspliced","",true,false),
        Spec::new("sequence-dictionary","",false,false),
        Spec::new("use-jdk-deflater","jdk-deflater",true,false),
        Spec::new("use-jdk-inflater","jdk-inflater",true,false),
    ]);
    specs.extend(library::ARGUMENTS.iter().map(|(spec,_)| *spec));
    run_cli_with_temp(args,&specs,crate::gkl_bgzf::Level::Writer,|args,_|execute(args))
}
