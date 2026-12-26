//! Per-sample F1R2 counts, for a single sample and any number of its read groups.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    cigar_utils::{operation, CigarElement},
    collect_f1r2_counts_argument_collection::CollectF1R2CountsArgumentCollection,
    depth_one_histograms::DepthOneHistograms,
    f1r2_filter_constants::{BIN_NAME, MIDDLE_INDEX, NUM_KMERS, REFERENCE_CONTEXT_SIZE},
    failure::{Failure, HtsResult},
    get_sample_name_native::urlEncode,
    learn_read_orientation_model_native::archive::writeCountsTarGz,
    locus_walker_native::LocusWalker,
    math_utils::maxElementIndexInt,
    nucleotide::Nucleotide,
    pileup_element::PileupElement,
    queryname_sam::{exception, sam_error},
    read_orientation::ReadOrientation,
    read_walker_native::library,
    reference_context_native::ReferenceContext,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricsFile, StringHeader},
    util::{Histogram, SequenceUtil},
    SAMFileHeader, SAMRecord,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::HashMap as JavaMap};
use std::{
    collections::{HashMap, HashSet},
    fmt::Write,
    path::Path,
};

#[derive(Default)]
pub(crate) struct ReadPileup {
    counts: [i32; 4],
    f1r2: [i32; 4],
    indels: i32,
    balance: i64,
    maxBelow: Option<i32>,
    minAbove: Option<i32>,
}

impl ReadPileup {
    // The median is needed only for one threshold. A tied partition
    // compares the average of its two central values, without rounding.
    fn addMappingQuality(&mut self, quality: i32, threshold: i32) {
        if quality < threshold {
            self.balance -= 1;
            self.maxBelow = Some(self.maxBelow.map_or(quality, |q| q.max(quality)));
        } else {
            self.balance += 1;
            self.minAbove = Some(self.minAbove.map_or(quality, |q| q.min(quality)));
        }
    }
    fn isPileupGood(&self, depth: i32, threshold: i32) -> bool {
        if depth <= 0 || self.indels > depth / 100 {
            return false;
        }
        if self.balance != 0 {
            return self.balance > 0;
        }
        matches!((self.maxBelow,self.minAbove), (Some(a),Some(b))
            if i64::from(a)+i64::from(b)>=2*i64::from(threshold))
    }
}

struct ContextCounts {
    reference: Histogram<i32>,
    alternate: DepthOneHistograms,
}
pub(crate) struct F1R2CountsCollector<'a> {
    reference: &'a mut ReferenceContext,
    args: CollectF1R2CountsArgumentCollection,
    sample: String,
    groups: HashSet<String>,
    contexts: HashMap<String, ContextCounts>,
    records: String,
    cigar: Vec<CigarElement>,
    events: Vec<usize>,
    include: bool,
    f1r2: bool,
    mapQual: i32,
}

impl<'a> F1R2CountsCollector<'a> {
    pub(crate) fn new(
        args: CollectF1R2CountsArgumentCollection,
        header: &SAMFileHeader,
        reference: &'a mut ReferenceContext,
    ) -> HtsResult<Self> {
        let samples: HashSet<_> = header
            .getReadGroups()
            .iter()
            .filter_map(|rg| rg.getSample())
            .collect();
        if samples.len() != 1 {
            return Err(Failure(
                69,
                "CollectF1R2Counts currently requires a single sample.".into(),
            ));
        }
        let sample = samples.into_iter().next().unwrap().to_owned();
        if sample.contains(['\n', '\r', '"', '\t', '\\']) {
            return Err(Failure(
                69,
                "Quoted sample names are not supported for F1R2 counts.".into(),
            ));
        }
        let groups = header
            .getReadGroups()
            .iter()
            .filter(|rg| rg.getSample() == Some(sample.as_str()))
            .filter_map(|rg| rg.getReadGroupId().map(str::to_owned))
            .collect();
        let mut contexts = HashMap::new();
        for k in SequenceUtil::generateAllKmers(REFERENCE_CONTEXT_SIZE as i32).map_err(internal)? {
            let context = String::from_utf8(k).map_err(internal)?;
            let mut reference = Histogram::withLabels(BIN_NAME, &context);
            reference.prefillBins(1..=args.maxDepth);
            let alternate = DepthOneHistograms::new(&context, args.maxDepth);
            contexts.insert(
                context,
                ContextCounts {
                    reference,
                    alternate,
                },
            );
        }
        let records=format!("#<METADATA>SAMPLE={sample}\ncontext\tref_count\talt_count\tref_f1r2\talt_f1r2\tdepth\talt\n");
        Ok(Self {
            reference,
            args,
            sample,
            groups,
            contexts,
            records,
            cigar: Vec::new(),
            events: Vec::new(),
            include: false,
            f1r2: false,
            mapQual: 0,
        })
    }

    fn process(&mut self, contig: &str, pos: i32, pileup: &ReadPileup) -> HtsResult<()> {
        if pos <= 1 {
            return Ok(());
        }
        let context = self
            .reference
            .getBases(contig, pos - 1, pos.saturating_add(1))?;
        if context.len() != REFERENCE_CONTEXT_SIZE || context.contains(&b'N') {
            return Ok(());
        }
        let reference = Nucleotide::decode(context[MIDDLE_INDEX]);
        let refIndex = reference.ordinal();
        let depth = pileup.counts.into_iter().fold(0i32, i32::wrapping_add);
        if !pileup.isPileupGood(depth, self.args.minMedianMapQual) {
            return Ok(());
        }
        let context = std::str::from_utf8(&context).map_err(internal)?;
        let bins = self
            .contexts
            .get_mut(context)
            .ok_or_else(|| internal("Unknown reference context"))?;
        let mut candidates = pileup.counts;
        candidates[refIndex] = -1;
        let altIndex = maxElementIndexInt(&candidates);
        let altCount = pileup.counts[altIndex];
        if altCount == 0 {
            bins.reference.increment(depth.min(self.args.maxDepth));
            return Ok(());
        }
        let alt = Nucleotide::STANDARD_BASES[altIndex];
        let altF1R2 = pileup.f1r2[altIndex];
        if altCount == 1 {
            let orientation = if altF1R2 == 1 {
                ReadOrientation::F1R2
            } else {
                ReadOrientation::F2R1
            };
            bins.alternate.increment(alt, orientation, depth);
        } else {
            let refCount = pileup.counts[refIndex];
            let refF1R2 = pileup.f1r2[refIndex];
            // The table depth omits third and fourth alleles, unlike the
            // histogram depth and the indel heuristic.
            writeln!(
                &mut self.records,
                "{context}\t{refCount}\t{altCount}\t{refF1R2}\t{altF1R2}\t{}\t{}",
                refCount.wrapping_add(altCount),
                alt.encodeAsString()
            )
            .unwrap();
        }
        Ok(())
    }

    pub(crate) fn closeAndArchiveFiles(mut self, output: &Path, success: bool) -> HtsResult<()> {
        let encoded = urlEncode(&self.sample);
        let mut tables = Vec::with_capacity(3);
        if success {
            let mut order = JavaMap::<JStr, String>::withCapacity(NUM_KMERS as i32)
                .map_err(|_| internal("Invalid context map capacity"))?;
            for k in
                SequenceUtil::generateAllKmers(REFERENCE_CONTEXT_SIZE as i32).map_err(internal)?
            {
                let key = String::from_utf8(k).map_err(internal)?;
                order
                    .put(JStr::from(key.as_str()), key)
                    .map_err(|_| internal("Cannot preserve context order"))?;
            }
            let file = || -> HtsResult<MetricsFile<i32>> {
                let mut m = MetricsFile::new();
                m.addHeader(StringHeader::withValue(&self.sample).map_err(internal)?);
                Ok(m)
            };
            let mut reference = file()?;
            let mut alternate = file()?;
            for k in order
                .values()
                .map_err(|_| internal("Cannot enumerate context map"))?
            {
                let counts = self
                    .contexts
                    .remove(k)
                    .ok_or_else(|| internal("Missing reference context"))?;
                reference.addHistogram(counts.reference);
                for histogram in counts.alternate.getHistograms() {
                    alternate.addHistogram(histogram);
                }
            }
            // Java archives File.listFiles() order, which depends on the file system.
            // Keep both named metrics before the design matrix, as on the target FS.
            for (extension, m) in [("alt_histogram", alternate), ("ref_histogram", reference)] {
                let mut bytes = Vec::new();
                m.write(&mut bytes).map_err(internal)?;
                tables.push((
                    format!("{encoded}.{extension}"),
                    String::from_utf8(bytes).map_err(internal)?,
                ));
            }
        }
        tables.push((format!("{encoded}.alt_table"), self.records));
        writeCountsTarGz(output, &tables).map_err(|_| user("Could not create tar.gz file"))
    }
}

impl LocusWalker for F1R2CountsCollector<'_> {
    type Pileup = ReadPileup;
    const INCLUDE_DELETIONS: bool = true;
    const CHECK_UNMAPPED: bool = true;
    fn emitEmptyLoci(&self) -> bool {
        false
    }
    fn prepareRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.include = library::read_group(read)?.is_some_and(|id| self.groups.contains(id));
        if !self.include {
            return Ok(());
        }
        let flags = read.getFlags();
        self.f1r2 = (flags & 0x10 != 0) != (flags & 0x41 == 0x41);
        self.mapQual = read.getMappingQuality();
        self.events.clear();
        let cigar = read.getCigar().map_err(sam_error)?;
        if cigar.numCigarElements() <= 1 {
            return Ok(());
        }
        self.cigar.clear();
        for op in cigar {
            self.cigar.push(operation(
                op.getOperator().enumToCharacter(),
                op.getLength(),
            ));
        }
        let mut offset = 0i32;
        for (i, item) in self.cigar.iter().enumerate() {
            if !item.consumes_read_bases {
                continue;
            }
            let first = offset;
            offset = offset.wrapping_add(item.length);
            if !item.consumes_reference_bases || item.length <= 0 {
                continue;
            }
            let last = offset.wrapping_sub(1);
            let start = PileupElement::new(self.cigar.as_slice(), first, item, i as i32, 0);
            let end =
                PileupElement::new(self.cigar.as_slice(), last, item, i as i32, item.length - 1);
            let bounds = |e| exception("java.lang.IndexOutOfBoundsException", e);
            if start.isAfterInsertion().map_err(bounds)? {
                self.events.push(first as usize);
            }
            if end.isBeforeDeletionStart().map_err(bounds)? {
                self.events.push(last as usize);
            }
        }
        Ok(())
    }
    fn addDeletion(&self, pileup: &mut ReadPileup) {
        // A CIGAR deletion has no read offset to look up. PileupElement.getQual()
        // returns DELETION_QUAL (16) for it, even when the flanks have lower BQ.
        const DELETION_QUAL: i32 = 16;
        if self.include && DELETION_QUAL > self.args.minBaseQuality {
            pileup.addMappingQuality(self.mapQual, self.args.minMedianMapQual);
            pileup.indels = pileup.indels.wrapping_add(1);
        }
    }
    fn addAlignedBase(&self, pileup: &mut ReadPileup, offset: usize, base: u8, quality: i8) {
        if !self.include || i32::from(quality) <= self.args.minBaseQuality {
            return;
        }
        if self.events.contains(&offset) {
            pileup.indels = pileup.indels.wrapping_add(1);
        }
        self.addBase(pileup, base, quality);
    }
    fn addBase(&self, pileup: &mut ReadPileup, base: u8, _quality: i8) {
        pileup.addMappingQuality(self.mapQual, self.args.minMedianMapQual);
        let idx = simpleBaseToBaseIndex(base);
        if idx >= 0 {
            let i = idx as usize;
            pileup.counts[i] = pileup.counts[i].wrapping_add(1);
            if self.f1r2 && Nucleotide::decode(base) == Nucleotide::STANDARD_BASES[i] {
                pileup.f1r2[i] = pileup.f1r2[i].wrapping_add(1);
            }
        }
    }
    fn apply(
        &mut self,
        contig: &str,
        pos: i32,
        _refBase: u8,
        pileup: &ReadPileup,
    ) -> HtsResult<()> {
        self.process(contig, pos, pileup)
    }
}
