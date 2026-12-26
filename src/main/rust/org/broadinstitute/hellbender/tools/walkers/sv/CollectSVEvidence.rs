//! CollectSVEvidence.java. Read traversal, split and paired reads, site depth
//! and read-start depth share one pass over a coordinate-sorted alignment.
#![allow(non_snake_case)]
use crate::{
    abstract_evidence_sort_merger::{AbstractEvidenceSortMerger, PointEvidence, Sink},
    annotation_utils_native::formatTwoDecimals,
    copy_number_argument_validation_utils::integer,
    depth_evidence::DepthEvidence,
    discordant_pair_evidence::DiscordantPairEvidence,
    failure::{Failure, HtsResult},
    feature_output_codec::DepthSink,
    feature_output_codec_finder::{find, OutputCodec},
    feature_sink::FeatureSink,
    feature_walker::FeatureWalker,
    queryname_sam::{exception, run_cli_with_temp, sam_error},
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    read_walker_native::{library, sam::traverse_sam, ARGS},
    required_interval_argument_collection::checkIndex,
    site_depth::SiteDepth,
    split_read_evidence::SplitReadEvidence,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Locatable, CigarOperator, SAMRecord, SAMSequenceDictionary as Dictionary},
    tribble::{bed::BEDCodec, AbstractFeatureReader, IntervalList::IntervalListCodec},
    variant::{variantcontext::VariantContext, vcf::{VCFCodec, VCFFileReader, VCFReader}},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, HashSet, VecDeque},
    ffi::OsStr,
    io,
    process::ExitCode,
};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("pe-file","PE",false,false),
    Spec::new("sr-file","SR",false,false),
    Spec::new("sd-file","SD",false,false),
    Spec::new("site-depth-locs-vcf","F",false,false),
    Spec::new("depth-evidence-file","RD",false,false),
    Spec::new("depth-summary-file","DS",false,false),
    Spec::new("depth-evidence-intervals","DI",false,false),
    Spec::new("depth-evidence-min-mapq","",false,false),
    Spec::new("site-depth-min-mapq","",false,false),
    Spec::new("site-depth-min-baseq","",false,false),
    Spec::new("sample-name","",false,false).required(),
    Spec::new("compression-level","",false,false),
    Spec::new("sequence-dictionary","",false,false),
    Spec::new("use-jdk-deflater","jdk-deflater",true,false),
    Spec::new("use-jdk-inflater","jdk-inflater",true,false),
];

fn output(
    path: &str, suffix: &str, name: &str, kind: &str,
) -> HtsResult<(HtsPath, OutputCodec)> {
    let dest = HtsPath::new(path).map_err(user)?;
    let filename = dest.toPath().map_err(user)?.to_string_lossy();
    if let Ok(codec) = find(&filename) {
        if codec.getFeatureType() == kind {
            return Ok((dest, codec));
        }
    }
    Err(user(format!(
        "Attempting to write {name} to a file that can't be read as {name}: {filename}.  The file name should end with \".{suffix}.txt\", \".{suffix}.txt.gz\", or \".{suffix}.bci\"."
    )))
}

fn makeSink<F: PointEvidence>(
    path: &str, suffix: &str, name: &str, dict: &Dictionary,
    sample: &str, level: i32, jdk: bool,
) -> HtsResult<Sink<F>> {
    let (dest, codec) = output(path,suffix,name,F::NAME)?;
    AbstractEvidenceSortMerger::<F>::makeSink(
        dest.toPath().map_err(user)?,codec.bci,dict.clone(),vec![sample.to_string()],level,jdk,
    )
}

#[derive(Default)]
struct PairOutputs {
    peWriter: Option<Sink<DiscordantPairEvidence>>,
    srWriter: Option<Sink<SplitReadEvidence>>,
}

impl PairOutputs {
    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(pe) = self.peWriter.take() { pe.close()?; }
        if let Some(sr) = self.srWriter.take() { sr.close()?; }
        Ok(())
    }
}

struct CollectSVEvidence<'a> {
    sequenceDictionary: Dictionary,
    sampleName: String,
    writers: PairOutputs,
    observedDiscordantNames: HashSet<String>,
    discordantPairs: Vec<DiscordantPairEvidence>,
    currentDiscordantPosition: i32,
    currentChrom: String,
    // SplitPosComparator orders by reference position, then LEFT before RIGHT.
    splitPosBuffer: BTreeMap<(i32,bool),i32>,
    siteDepthCounter: Option<SiteDepthCounter<'a>>,
    depthEvidenceCollector: Option<DepthEvidenceCollector<'a>>,
    depthSummary: Option<String>,
    failed: bool,
}

impl CollectSVEvidence<'_> {
    fn getReportableDiscordantReadPair(&mut self, read: &SAMRecord) -> HtsResult<Option<DiscordantPairEvidence>> {
        if !read.getReadPairedFlag() {
            return Err(exception("java.lang.IllegalStateException","Cannot get mate information for an unpaired read"));
        }
        let contig = read.getReferenceName();
        let mate = read.getMateReferenceName();
        let pos = read.getAlignmentStart();
        let matePos = read.getMateAlignmentStart();
        let index = |s:&str| self.sequenceDictionary.getSequenceIndex(s);
        match (index(contig),pos).cmp(&(index(mate),matePos)) {
            Ordering::Greater => return Ok(None),
            Ordering::Equal => {
                let key = read.getReadName().unwrap_or_default();
                if self.observedDiscordantNames.remove(key) { return Ok(None); }
                self.observedDiscordantNames.insert(key.to_string());
            }
            Ordering::Less => {}
        }
        Ok(Some(DiscordantPairEvidence {
            sample:self.sampleName.clone(),contig:contig.to_owned(),position:pos,
            startStrand:!read.getReadNegativeStrandFlag(),
            endContig:mate.to_owned(),endPosition:matePos,endStrand:read.getFlags() & 0x20 == 0,
        }))
    }

    fn reportDiscordantReadPair(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if self.currentDiscordantPosition != read.getAlignmentStart() {
            self.flushDiscordantReadPairs()?;
            self.currentDiscordantPosition = read.getAlignmentStart();
            self.observedDiscordantNames.clear();
        }
        if let Some(ev) = self.getReportableDiscordantReadPair(read)? { self.discordantPairs.push(ev); }
        Ok(())
    }

    fn flushDiscordantReadPairs(&mut self) -> HtsResult<()> {
        if let Some(writer) = &mut self.writers.peWriter {
            let index = |s:&str| self.sequenceDictionary.getSequenceIndex(s);
            self.discordantPairs.sort_by_key(|p| (
                index(&p.contig),p.position,!p.startStrand,index(&p.endContig),p.endPosition,!p.endStrand,
            ));
            for pair in self.discordantPairs.drain(..) { writer.write(&pair)?; }
        }
        Ok(())
    }

    fn getSplitPosition(read: &SAMRecord) -> HtsResult<Option<(i32,bool)>> {
        let cigar=read.getCigar().map_err(sam_error)?;
        let first = cigar.getFirstCigarElement().map(|c| c.getOperator());
        let last = cigar.getLastCigarElement().map(|c| c.getOperator());
        let start = read.getAlignmentStart();
        Ok(match (first,last) {
            (Some(CigarOperator::M),Some(CigarOperator::S)) => Some((start.wrapping_add(cigar.getReferenceLength()),true)),
            (Some(CigarOperator::S),Some(CigarOperator::M)) => Some((start,false)),
            _ => None,
        })
    }

    fn countSplitRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let Some(split) = Self::getSplitPosition(read)? else { return Ok(()); };
        if self.currentChrom != read.getReferenceName() {
            self.flushSplitCounts(None)?;
            self.currentChrom.clear();
            self.currentChrom.push_str(read.getReferenceName());
        } else {
            self.flushSplitCounts(Some(read.getAlignmentStart().wrapping_sub(1)))?;
        }
        let count = self.splitPosBuffer.entry(split).or_default();
        *count = count.wrapping_add(1);
        Ok(())
    }

    fn flushSplitCounts(&mut self, before: Option<i32>) -> HtsResult<()> {
        if let Some(writer) = &mut self.writers.srWriter {
            while let Some(entry) = self.splitPosBuffer.first_entry() {
                let (position,strand) = *entry.key();
                if before.is_some_and(|bound| position >= bound) { break; }
                writer.write(&SplitReadEvidence {
                    sample:self.sampleName.clone(),contig:self.currentChrom.clone(),
                    position,count:entry.remove(),strand,
                })?;
            }
        }
        Ok(())
    }

    fn apply(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let flags = read.getFlags();
        let unmappedMate = read.getReadPairedFlag() &&
            (flags & 8 != 0 || read.getMateAlignmentStart()==0 || read.getMateReferenceName()=="*");
        if !unmappedMate && !read.isSecondaryOrSupplementary() {
            if self.writers.srWriter.is_some() { self.countSplitRead(read)?; }
            if self.writers.peWriter.is_some() && flags & 3 != 3 { self.reportDiscordantReadPair(read)?; }
        }
        if let Some(sd) = &mut self.siteDepthCounter { sd.apply(read,&self.sequenceDictionary)?; }
        if let Some(rd) = &mut self.depthEvidenceCollector { rd.apply(read,&self.sequenceDictionary)?; }
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        self.flushSplitCounts(None)?;
        self.flushDiscordantReadPairs()?;
        if let Some(sd) = self.siteDepthCounter.take() { sd.close()?; }
        if let Some(rd) = self.depthEvidenceCollector.take() {
            rd.close(self.depthSummary.as_deref(),&self.sampleName)?;
        }
        Ok(())
    }
}

type VariantIterator<'a> = Box<dyn Iterator<Item=io::Result<VariantContext>> + 'a>;

// Keep the first biallelic SNP at each increasing coordinate. The source is
// independent of the read -L arguments, so even sites beyond the last read
// must be emitted, in source order, with zero counts.
pub(crate) struct BAFSiteIterator<'a> {
    source: VariantIterator<'a>,
    last: Option<(String,i32)>,
}

impl<'a> BAFSiteIterator<'a> {
    pub(crate) fn new(source: VariantIterator<'a>) -> Self {
        Self { source, last:None }
    }
    pub(crate) fn advance(&mut self) -> HtsResult<Option<VariantContext>> {
        for item in self.source.by_ref() {
            let vc = item.map_err(user)?;
            if vc.isSNP() && vc.isBiallelic()
                && !self.last.as_ref().is_some_and(|(c,p)| c==vc.getContig() && *p>=vc.getStart())
            {
                self.last = Some((vc.getContig().to_owned(),vc.getStart()));
                return Ok(Some(vc));
            }
        }
        Ok(None)
    }
}

fn compareLocus(
    index: i32, pos: i32, target: i32, start: i32, end: i32,
) -> Ordering {
    match index.cmp(&target) {
        Ordering::Equal if pos < start => Ordering::Less,
        Ordering::Equal if pos > end => Ordering::Greater,
        cmp => cmp,
    }
}

struct SiteDepthCounter<'a> {
    sampleName: String,
    writer: Sink<SiteDepth>,
    minMapQ: i32,
    minQ: i32,
    snpSourceItr: BAFSiteIterator<'a>,
    siteDepthQueue: VecDeque<(i32,SiteDepth)>,
}

impl SiteDepthCounter<'_> {
    fn readNextLocus(&mut self, dict: &Dictionary) -> HtsResult<bool> {
        let Some(vc) = self.snpSourceItr.advance()? else { return Ok(false); };
        let locus = SiteDepth { sample:self.sampleName.clone(),
            contig:vc.getContig().to_owned(), position:vc.getStart(), depths:[0;4] };
        self.siteDepthQueue.push_back((dict.getSequenceIndex(vc.getContig()),locus));
        Ok(true)
    }

    fn apply(&mut self, read: &SAMRecord, dict: &Dictionary) -> HtsResult<()> {
        if read.getMappingQuality() < self.minMapQ || self.siteDepthQueue.is_empty() { return Ok(()); }
        let index = dict.getSequenceIndex(read.getReferenceName());
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        while let Some((rank,site)) = self.siteDepthQueue.front() {
            if compareLocus(*rank,site.position,index,start,end) != Ordering::Less { break; }
            self.writer.write(site)?;
            self.siteDepthQueue.pop_front();
            if self.siteDepthQueue.is_empty() && !self.readNextLocus(dict)? { return Ok(()); }
        }
        while let Some((rank,site)) = self.siteDepthQueue.back() {
            if compareLocus(*rank,site.position,index,start,end) == Ordering::Greater
                || !self.readNextLocus(dict)? { break; }
        }
        if self.siteDepthQueue.front().is_some_and(|(rank,s)| *rank==index && s.position<=end) {
            self.walkReadMatches(read,index)?;
        }
        Ok(())
    }

    fn walkReadMatches(&mut self, read: &SAMRecord, index: i32) -> HtsResult<()> {
        let boundary = getAdaptorBoundary(read)?;
        let calls = read.getReadBases().unwrap_or_default();
        let quals = read.getBaseQualities().unwrap_or_default();
        for block in read.getAlignmentBlocks().map_err(sam_error)? {
            let opStart = block.getReferenceStart();
            let opEnd = opStart.wrapping_add(block.getLength()).wrapping_sub(1);
            for (rank,site) in &mut self.siteDepthQueue {
                match compareLocus(*rank,site.position,index,opStart,opEnd) {
                    Ordering::Greater => break,
                    Ordering::Less => continue,
                    Ordering::Equal => {}
                }
                if isBaseInsideAdaptor(read,boundary,site.position) { continue; }
                let offset = (block.getReadStart() - 1 + (site.position-opStart)) as usize;
                let bounds = |n:usize| exception("java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {offset} out of bounds for length {n}"));
                let qual = *quals.get(offset).ok_or_else(|| bounds(quals.len()))? as i8;
                if (qual as i32) < self.minQ { continue; }
                let call = *calls.get(offset).ok_or_else(|| bounds(calls.len()))?;
                let base = match call.to_ascii_uppercase() {
                    b'A'=>0,b'C'=>1,b'G'=>2,b'T'=>3,_=>continue,
                };
                site.depths[base]=site.depths[base].wrapping_add(1);
            }
        }
        Ok(())
    }

    fn close(mut self) -> HtsResult<()> {
        for (_,site) in self.siteDepthQueue.drain(..) { self.writer.write(&site)?; }
        while let Some(vc) = self.snpSourceItr.advance()? {
            self.writer.write(&SiteDepth { sample:self.sampleName.clone(),contig:vc.getContig().to_owned(),
                position:vc.getStart(),depths:[0;4] })?;
        }
        self.writer.close()
    }
}

struct CountCounter {
    lowCounts: Box<[i32;3000]>,
    highCounts: BTreeMap<i32,i32>,
    nCounts: i64,
    totalCounts: i64,
}

impl CountCounter {
    fn new() -> Self {
        Self { lowCounts:Box::new([0;3000]), highCounts:BTreeMap::new(), nCounts:0, totalCounts:0 }
    }

    fn addCount(&mut self, count: i32) {
        self.nCounts += 1;
        self.totalCounts = self.totalCounts.wrapping_add(i64::from(count));
        let freq = if let Some(slot) = self.lowCounts.get_mut(count as usize) {
            slot
        } else {
            self.highCounts.entry(count).or_default()
        };
        *freq = freq.wrapping_add(1);
    }

    fn getQuartiles(&self) -> [i32;4] {
        let mut result = [0;4];
        let mut q = 0usize;
        let mut counts = 0i32;
        let low = self.lowCounts.iter().enumerate().map(|(i,n)| (i as i32,*n));
        for (value,n) in low.chain(self.highCounts.iter().map(|(&i,&n)| (i,n))) {
            counts = counts.wrapping_add(n);
            while q < result.len() && i64::from(counts) >= ((q as i64+1)*self.nCounts+3)/4 {
                result[q] = value;
                q += 1;
            }
        }
        result
    }

    fn getMeanCount(&self) -> f64 {
        self.totalCounts as f64 / self.nCounts as f64
    }
}

type IntervalIterator<'a> = Box<dyn Iterator<Item=HtsResult<DepthEvidence>> + 'a>;

fn intervals<'a, F: Locatable + 'a>(
    source: impl Iterator<Item=io::Result<F>> + 'a,
) -> IntervalIterator<'a> {
    Box::new(source.map(|record| {
        let loc = record.map_err(user)?;
        Ok(DepthEvidence::new(
            loc.getContig().unwrap_or_default(),loc.getStart(),loc.getEnd(),vec![0],
        ))
    }))
}

struct DepthEvidenceCollector<'a> {
    countCounter: CountCounter,
    writer: DepthSink,
    intervalIterator: IntervalIterator<'a>,
    minMapQ: i32,
    depthEvidence: Option<DepthEvidence>,
    summedIntervalLengths: i64,
    nIntervals: i64,
}

impl DepthEvidenceCollector<'_> {
    fn advance(&mut self) -> HtsResult<()> {
        self.depthEvidence = self.intervalIterator.next().transpose()?;
        if let Some(next) = &self.depthEvidence {
            self.summedIntervalLengths += i64::from(next.getEnd()-next.getStart()+1);
            self.nIntervals += 1;
        }
        Ok(())
    }
    fn apply(&mut self, read: &SAMRecord, dict: &Dictionary) -> HtsResult<()> {
        if read.getMappingQuality() < self.minMapQ || self.depthEvidence.is_none() { return Ok(()); }
        let rank = dict.getSequenceIndex(read.getReferenceName());
        while let Some(current) = self.depthEvidence.as_mut() {
            let cmp = compareLocus(rank,read.getAlignmentStart(),dict.getSequenceIndex(current.getContig()),
                current.getStart(),current.getEnd());
            match cmp {
                Ordering::Less => return Ok(()),
                Ordering::Equal => {
                    let count = &mut current.getCountsMut()[0];
                    *count = count.wrapping_add(1);
                    return Ok(());
                }
                Ordering::Greater => {
                    self.countCounter.addCount(current.getCounts()[0]);
                    self.writer.write(self.depthEvidence.take().expect("current interval"))?;
                    self.advance()?;
                }
            }
        }
        Ok(())
    }
    fn close(mut self, summary: Option<&str>, sample: &str) -> HtsResult<()> {
        if let Some(last) = self.depthEvidence.take() {
            self.countCounter.addCount(last.getCounts()[0]);
            self.writer.write(last)?;
            // The Java summary includes trailing zeros in the histogram, but
            // its interval count and total length only include reached loci.
            for entry in self.intervalIterator {
                self.writer.write(entry?)?;
                self.countCounter.addCount(0);
            }
        }
        self.writer.close()?;
        if let Some(raw) = summary {
            Self::reportSummaryStats(raw,sample,&self.countCounter,self.nIntervals,self.summedIntervalLengths)?;
        }
        Ok(())
    }

    fn reportSummaryStats(
        raw: &str, sample: &str, counts: &CountCounter, n: i64, length: i64,
    ) -> HtsResult<()> {
        let [q25,q50,q75,_] = counts.getQuartiles();
        let mean=formatTwoDecimals(counts.getMeanCount());
        let output = format!(
            "rd_q25\t{sample}\t{q25}\nrd_q50\t{sample}\t{q50}\nrd_q75\t{sample}\t{q75}\nrd_mean\t{sample}\t{mean}\nrd_num_intervals\t{sample}\t{n}\nrd_intervals_size\t{sample}\t{length}\n"
        );
        let path = HtsPath::new(raw).map_err(user)?;
        std::fs::write(path.toPath().map_err(user)?,output).map_err(|_|
            user(format!("Can't write depth evidence summary statistics to {raw}")))
    }
}

fn inputPath(raw: &str) -> HtsResult<HtsPath> {
    let file = HtsPath::new(raw).map_err(user)?;
    if !file.toPath().map_err(user)?.try_exists().map_err(user)? {
        return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",file.getURIString())));
    }
    Ok(file)
}

#[track_caller]
fn writerError(err: Failure) -> Failure {
    if err.1.eq_ignore_ascii_case("invalid compression level") {
        return Failure(3,format!("java.lang.IllegalArgumentException\nRust source: {}",std::panic::Location::caller()));
    }
    err
}

impl Drop for PairOutputs {
    fn drop(&mut self) {
        // onTraversalStart failures release only the already-installed PE/SR
        // outputs. Do not finalize unfinished site or depth counters.
        let _ = self.closeTool();
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let sample = args.get("sample-name").expect("required sample-name");
    let level = integer(args,"compression-level",4)?;
    let minDepthEvidenceMapQ = integer(args,"depth-evidence-min-mapq",0)?;
    let minMapQ = integer(args,"site-depth-min-mapq",30)?;
    let minQ = integer(args,"site-depth-min-baseq",20)?;
    let jdk = args.get("use-jdk-deflater")==Some("true");
    let mut snpSource = None;
    let mut beds = None;
    let mut lists = None;
    let mut variants = None;
    traverse_sam(
        args, &["WellformedReadFilter","MappedReadFilter","NotDuplicateReadFilter"],
        |header| {
            let dict = FeatureWalker::getBestAvailableSequenceDictionary(args)?
                .unwrap_or_else(|| header.getSequenceDictionary().clone());
            let mut writers = PairOutputs::default();
            if let Some(raw) = args.get("pe-file") {
                writers.peWriter = Some(makeSink(raw,"pe","discordant pair evidence",&dict,sample,level,jdk)
                    .map_err(writerError)?);
            }
            if let Some(raw) = args.get("sr-file") {
                writers.srWriter = Some(makeSink(raw,"sr","split read evidence",&dict,sample,level,jdk)
                    .map_err(writerError)?);
            }

            let siteDepthCounter = match (args.get("site-depth-locs-vcf"), args.get("sd-file")) {
                (Some(snp),Some(dest)) => {
                    let writer = makeSink(dest,"sd","site depth evidence",&dict,sample,level,jdk)
                        .map_err(writerError)?;
                    let input = inputPath(snp)?;
                    let source = snpSource.insert(VCFFileReader::withRequirement(
                        input.toPath().map_err(user)?,false,
                    ).map_err(user)?);
                    checkIndex(snp,None,source.isQueryable().map_err(user)?)?;
                    let other = source.getFileHeader().getSequenceDictionary().map_err(user)?
                        .ok_or_else(|| exception("java.lang.NullPointerException","Missing sequence dictionary"))?;
                    dict.assertSameDictionary(&other).map_err(|e| exception("java.lang.AssertionError",e))?;
                    let mut counter=SiteDepthCounter {
                        sampleName:sample.to_string(),writer,minMapQ,minQ,
                        snpSourceItr:BAFSiteIterator::new(source.iterator().map_err(user)?),
                        siteDepthQueue:VecDeque::with_capacity(100),
                    };
                    counter.readNextLocus(&dict)?;
                    Some(counter)
                }
                (Some(_),None) => return Err(user("Having specified a site-depth-locs-vcf input, you must also supply an sd-file for output.")),
                (None,Some(_)) => return Err(user("Having specified an sd-file for output, you must also supply a site-depth-locs-vcf as input.")),
                _ => None,
            };
            let depthEvidenceCollector = match (args.get("depth-evidence-intervals"), args.get("depth-evidence-file")) {
                (Some(spec),Some(dest)) => {
                    let (path,codec) = output(dest,"rd","depth evidence","DepthEvidence")?;
                    let mut writer=codec.makeSink(path.toPath().map_err(user)?,dict.clone(),
                        &[sample.to_owned()],level).map_err(writerError)?;
                    if let DepthSink::Text(text) = &mut writer { text.setIndexDeflater(jdk); }
                    inputPath(spec)?;
                    let lower=spec.to_ascii_lowercase();
                    let name=lower.strip_suffix(".gz").unwrap_or(&lower);
                    macro_rules! openIntervals {
                        ($owner:ident, $codec:expr) => {{
                            let reader = $owner.insert(AbstractFeatureReader::getFeatureReaderWithRequirement(
                                spec,$codec,false,
                            ).map_err(user)?);
                            checkIndex(spec,None,reader.hasIndex().map_err(user)?)?;
                            intervals(reader.iterator().map_err(user)?)
                        }};
                    }
                    let intervalIterator = if name.ends_with(".bed") {
                        openIntervals!(beds,BEDCodec::new())
                    } else if name.ends_with(".interval_list") {
                        openIntervals!(lists,IntervalListCodec::new())
                    } else if name.ends_with(".vcf") {
                        openIntervals!(variants,VCFCodec::new())
                    } else {
                        return Err(Failure(69,"Unsupported depth-evidence interval format".to_owned()));
                    };
                    let mut rd=DepthEvidenceCollector {
                        countCounter:CountCounter::new(),writer,intervalIterator,minMapQ:minDepthEvidenceMapQ,
                        depthEvidence:None,summedIntervalLengths:0,nIntervals:0,
                    };
                    rd.advance()?;
                    if rd.depthEvidence.is_none() { return Err(user(format!("{spec} contains no intervals."))); }
                    Some(rd)
                }
                (Some(_),None) => return Err(user("Having specified an depth-evidence-intervals input, you must also supply a depth-evidence-file for output.")),
                (None,Some(_)) => return Err(user("Having specified a depth-evidence-file for output, you must also supply depth-evidence-intervals as input.")),
                _ => None,
            };
            if writers.peWriter.is_none() && writers.srWriter.is_none() &&
                siteDepthCounter.is_none() && depthEvidenceCollector.is_none() {
                return Err(user("You must supply at least one output file: PE, SR, SD, or RD"));
            }
            Ok(CollectSVEvidence {
                sequenceDictionary:dict,sampleName:sample.to_string(),writers,
                observedDiscordantNames:HashSet::new(),discordantPairs:Vec::new(),
                currentDiscordantPosition:-1,currentChrom:String::new(),splitPosBuffer:BTreeMap::new(),
                siteDepthCounter,depthEvidenceCollector,failed:false,
                depthSummary:args.get("depth-summary-file").map(str::to_owned),
            })
        },
        |tool, read| {
            let result = tool.apply(&read);
            tool.failed = result.is_err();
            result
        },
        |tool| {
            let result = if tool.failed { Ok(()) } else { tool.onTraversalSuccess() };
            let closed = tool.writers.closeTool();
            result.and(closed)
        },
    )
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut specs = ARGS.to_vec();
    specs.retain(|s| s.name != "output");
    specs.extend_from_slice(FIELDS);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let mut assertion = false;
    let status = run_cli_with_temp(args,&specs,crate::gkl_bgzf::Level::Writer,|args,_| {
        interceptAssertion(execute(args), &mut assertion)
    });
    if assertion { ExitCode::FAILURE } else { status }
}

// SAMSequenceDictionary.assertSameDictionary throws an Error, not an
// Exception. It escapes GATK's exception handler and exits with status 1.
// Keep the actual Rust location in place of the JVM stack trace.
pub(crate) fn interceptAssertion(result: HtsResult<()>, assertion:&mut bool) -> HtsResult<()> {
    match result {
        Err(error) if error.0 == 3 && error.1.starts_with("java.lang.AssertionError: ") => {
            *assertion = true;
            let message = error.1;
            Err(Failure(3,format!("Exception in thread \"main\" {message}")))
        }
        other => other,
    }
}
