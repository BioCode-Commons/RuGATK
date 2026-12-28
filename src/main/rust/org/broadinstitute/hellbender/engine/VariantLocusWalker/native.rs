//! GenotypeGVCFs driving records from a local GenomicsDB workspace or gVCF.
//! Intervals have already been sorted, resolved and merged by the caller.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    genomicsdb_export::GenomicsDBFeatureReader,
    genomicsdb_options::GenomicsDBOptions,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeader, VCFIteratorBuilder};
use std::path::Path;

#[path = "local.rs"]
mod local;

fn read_error(e: std::io::Error) -> Failure {
    Failure(3, e.to_string())
}

/// Borrowed location for the duration of a single apply call. For a
/// by-variant traversal the interval is the original, unclipped record.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Location<'a> {
    pub contig: &'a str,
    pub start: i32,
    pub end: i32,
}

impl ruhtsjdk::htsjdk::samtools::util::Locatable for Location<'_> {
    fn getContig(&self) -> Option<&str> {
        Some(self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
}

pub struct VariantLocusWalker {
    driving: DrivingVariants,
}

enum DrivingVariants {
    GenomicsDB(GenomicsDBFeatureReader),
    Local(local::LocalVCF),
}

impl VariantLocusWalker {
    pub fn initializeDrivingVariants(
        workspace: &Path,
        options: GenomicsDBOptions<'_>,
    ) -> HtsResult<Self> {
        let driving =
            crate::feature_data_source_native::getGenomicsDBFeatureReader(workspace, options)?;
        Ok(Self { driving: DrivingVariants::GenomicsDB(driving) })
    }

    pub(crate) fn initializeLocalDrivingVariants(name: &str, limited: bool) -> HtsResult<Self> {
        Ok(Self { driving: DrivingVariants::Local(local::LocalVCF::open(name, limited)?) })
    }

    /// FeatureDataSource.getSequenceDictionary uses an index only when the
    /// header is missing contigs. Do not add inferred contig lines to the VCF.
    pub(crate) fn getSequenceDictionaryForDrivingVariants(
        &self, header: &VCFHeader,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        let dictionary = header.getSequenceDictionary().map_err(|e| Failure(3, e.to_string()))?;
        let indexed = match &self.driving {
            DrivingVariants::Local(reader) => reader.indexed.then_some(&reader.input),
            DrivingVariants::GenomicsDB(_) => None,
        };
        crate::feature_data_source_native::variant_track::dictionaryForVariants(dictionary, indexed)
    }

    /// VariantLocusWalker.onStartup runs this after GATKTool.onStartup.
    /// An empty interval set clears the restriction, even with an explicit -L.
    pub(crate) fn setIntervalsForTraversal(&self, ranges: &[SimpleInterval]) -> HtsResult<()> {
        if !ranges.is_empty() {
            if let DrivingVariants::Local(reader) = &self.driving {
                reader.requireRandomAccess("traversal by intervals")?;
            }
        }
        Ok(())
    }

    pub(crate) fn close(self) -> HtsResult<()> {
        match self.driving {
            DrivingVariants::GenomicsDB(_) => Ok(()),
            DrivingVariants::Local(reader) => reader.close(),
        }
    }

    /// A local reader owns the header for its entire traversal. In a database
    /// query the first partition stream is short-lived, so retain its header.
    pub(crate) fn headerForTraversal(&self) -> HtsResult<std::borrow::Cow<'_, VCFHeader>> {
        use std::borrow::Cow;
        match &self.driving {
            DrivingVariants::Local(reader) => Ok(Cow::Borrowed(&reader.header)),
            DrivingVariants::GenomicsDB(_) => self.getHeaderForVariants().map(Cow::Owned),
        }
    }

    /// Use the reader's first partition for the tool header. Each data
    /// stream still decodes its records against that stream's own header.
    pub fn getHeaderForVariants(&self) -> HtsResult<VCFHeader> {
        let stream = match &self.driving {
            DrivingVariants::GenomicsDB(db) => db.headerStream().map_err(read_error)?,
            DrivingVariants::Local(reader) => return Ok(reader.header.clone()),
        };
        let reader = VCFIteratorBuilder::new().open(stream).map_err(read_error)?;
        Ok(reader.getHeader().clone())
    }

    /// The default GenotypeGVCFs pipeline has identity transforms and
    /// ALLOW_ALL_VARIANTS. A record spanning two requests is delivered once.
    pub fn traverseByVariant(
        &self,
        intervals: &[SimpleInterval],
        mut apply: impl FnMut(Location<'_>, &[VariantContext]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseByVariantOwned(intervals, |vc, _| {
            let loc = Location {
                contig: vc.getContig(),
                start: vc.getStart(),
                end: vc.getEnd(),
            };
            apply(loc, std::slice::from_ref(&vc))
        })
    }

    /// Transfer the unshared lazy FORMAT payload to the singleton consumer.
    /// A clone here would force full genotype decoding even at reference sites
    /// that cannot emit. Borrow the header from the active partition only.
    pub fn traverseByVariantOwned(
        &self,
        intervals: &[SimpleInterval],
        mut apply: impl FnMut(VariantContext, &VCFHeader) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let db = match &self.driving {
            DrivingVariants::GenomicsDB(db) => db,
            DrivingVariants::Local(reader) => return reader.traverseByVariantOwned(intervals, apply),
        };
        let mut previous: Option<&SimpleInterval> = None;
        for interval in intervals {
            for stream in db.query(interval) {
                let mut rows = stream.map_err(read_error)?;
                while let Some(item) = rows.next() {
                    let vc = item.map_err(read_error)?;
                    let loc = Location {
                        contig: vc.getContig(),
                        start: vc.getStart(),
                        end: vc.getEnd(),
                    };
                    if previous.is_some_and(|last| {
                        last.getContig() == loc.contig
                            && last.getStart() <= loc.end
                            && last.getEnd() >= loc.start
                    }) {
                        continue;
                    }
                    SimpleInterval::validatePositions(Some(loc.contig), loc.start, loc.end)
                        .map_err(|e| Failure(3, e.to_string()))?;
                    apply(vc, rows.getHeader())?;
                }
            }
            previous = Some(interval);
        }
        Ok(())
    }

    /// GenotypeGVCFs by-variant traversal. Compact references still
    /// visit the original interval, in order, and advance the FASTA cache.
    pub fn traverseVariantSites(
        &self,
        intervals: &[SimpleInterval],
        bcf: bool,
        mut apply: impl FnMut(Location<'_>, Option<VariantContext>, &VCFHeader) -> HtsResult<()>,
    ) -> HtsResult<()> {
        use crate::genomicsdb_query_stream::reference_blocks::{self, Record};
        let db = match &self.driving {
            DrivingVariants::GenomicsDB(db) => db,
            DrivingVariants::Local(reader) => {
                // The callback owns the record and borrows its location. Keep
                // the contig for the run instead of cloning it at each site.
                let mut contig = String::new();
                return reader.traverseByVariantOwned(intervals, |vc, header| {
                    if contig != vc.getContig() {
                        vc.getContig().clone_into(&mut contig);
                    }
                    let loc = Location { contig: &contig, start: vc.getStart(), end: vc.getEnd() };
                    apply(loc, Some(vc), header)
                });
            }
        };
        // GenomicsDBFeatureReader.iterator traverses the array folders in
        // ChrArrayFolderComparator order. Only explicit interval queries
        // use the reference dictionary's order.
        let whole = intervals.is_empty().then(|| db.whole_partitions())
            .into_iter().flatten().map(|(config, range)| {
                let span = range.ok_or_else(|| Failure(69, "Expected contig partitions".into()))?;
                Ok::<_, Failure>((config, span.getContig(), span.getStart(), span.getEnd(), None))
            });
        let queries = intervals.iter().enumerate().flat_map(|(index, interval)| {
            let previous = index.checked_sub(1).map(|i| &intervals[i]);
            db.partitions_for(interval).map(move |(config, contig, lo, hi)| {
                Ok((config, contig, lo, hi, previous))
            })
        });
        // FeatureIntervalIterator.next obtains the next novel feature before
        // dispatching the current one. This is in addition to codec lookahead.
        // The unbounded iterator has no FeatureIntervalIterator wrapper.
        let mut emit = |contig: &str, record: Record, header: &VCFHeader| -> HtsResult<()> {
            let (chrom, start, end) = record.coordinates(contig);
            SimpleInterval::validatePositions(Some(chrom), start, end)
                .map_err(|e| Failure(3, e.to_string()))?;
            let actual = (chrom != contig).then(|| chrom.to_owned());
            let loc = Location { contig: actual.as_deref().unwrap_or(contig), start, end };
            let variant = match record {
                Record::Variant(vc) => Some(*vc),
                Record::Reference(_) => None,
            };
            apply(loc, variant, header)
        };
        let mut carry: Option<(&str, Record, std::sync::Arc<VCFHeader>)> = None;
        // A whole-workspace traversal and a single interval query visit
        // each partition at most once. Avoid retaining metadata in both.
        let mut cache = (intervals.len() > 1)
            .then(rugatk_genomicsdb::genomicsdb::query_metadata::QueryMetadataCache::default);
        for query in whole.chain(queries) {
            let (config, contig, lo, hi, previous) = query?;
            let mut pending = None;
            let header = reference_blocks::visit(config, contig, lo, hi, bcf, cache.as_mut(), |record, header| {
                if intervals.is_empty() {
                    return emit(contig, record, header);
                }
                if previous.is_some() {
                    let (chrom, start, end) = record.coordinates(contig);
                    // Java constructs the overlap interval before suppressing
                    // duplicate features, including the first row of a shard.
                    SimpleInterval::validatePositions(Some(chrom), start, end)
                        .map_err(|e| Failure(3, e.to_string()))?;
                    if !crate::feature_interval_iterator_native::featureIsNovel(
                        previous, chrom, start, end,
                    ) {
                        return Ok(());
                    }
                }
                if let Some(prior) = pending.replace(record) {
                    emit(contig, prior, header)?;
                } else if let Some((prior_contig, prior, prior_header)) = carry.take() {
                    emit(prior_contig, prior, &prior_header)?;
                }
                Ok(())
            })?;
            // Move only the last record and its shared header. An empty
            // partition must leave any earlier pending record untouched.
            if let Some(last) = pending {
                carry = Some((contig, last, header));
            }
        }
        if let Some((contig, last, header)) = carry {
            emit(contig, last, &header)?;
        }
        Ok(())
    }

    /// Keep overlapping features in input order. The same record can
    /// cover many loci. Visit each covered base without copying genotypes
    /// or constructing a fresh list at every position.
    pub fn traverseByLocus(
        &self,
        intervals: &[SimpleInterval],
        mut apply: impl FnMut(Location<'_>, &[VariantContext]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        const LOOKAHEAD: i32 = 100_000;
        let mut active = Vec::new();
        let mut visits = Vec::new();
        let mut window: Option<SimpleInterval> = None;
        for interval in intervals {
            let mut start = interval.getStart();
            loop {
                let stop = start.saturating_add(LOOKAHEAD - 1).min(interval.getEnd());
                if !window.as_ref().is_some_and(|w| {
                    w.getContig() == interval.getContig()
                        && w.getStart() <= start
                        && w.getEnd() >= stop
                }) {
                    if let Some(w) = &window {
                        self.walk_window(w, &visits, &mut active, &mut apply)?;
                        visits.clear();
                    }
                    // FeatureDataSource.refillQueryCache includes a lookahead.
                    // GenomicsDB clips END to the requested range, so shrinking
                    // this range would change the last block in a shard.
                    let end = stop.checked_add(LOOKAHEAD).ok_or_else(|| {
                        Failure(3, "java.lang.ArithmeticException: integer overflow".into())
                    })?;
                    window = Some(
                        SimpleInterval::new(Some(interval.getContig()), start, end)
                            .map_err(|e| Failure(3, e.to_string()))?,
                    );
                }
                visits.push((start, stop));
                if stop == interval.getEnd() {
                    break;
                }
                start = stop + 1;
            }
        }
        if let Some(w) = &window {
            self.walk_window(w, &visits, &mut active, &mut apply)?;
        }
        Ok(())
    }

    fn walk_window(
        &self,
        window: &SimpleInterval,
        visits: &[(i32, i32)],
        active: &mut Vec<VariantContext>,
        apply: &mut impl FnMut(Location<'_>, &[VariantContext]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let contig = window.getContig();
        let mut next = window.getStart();
        let mut index = 0;
        active.clear();
        let mut emit_before = |stop: i32, active: &mut Vec<VariantContext>| -> HtsResult<()> {
            while index < visits.len() {
                let (first, last) = visits[index];
                next = next.max(first);
                if next >= stop {
                    break;
                }
                let limit = stop.min(last + 1);
                while next < limit {
                    active.retain(|v| v.getEnd() >= next);
                    if active.is_empty() {
                        next = limit;
                        break;
                    }
                    apply(
                        Location {
                            contig,
                            start: next,
                            end: next,
                        },
                        active,
                    )?;
                    next += 1;
                }
                if next > last {
                    index += 1;
                }
            }
            Ok(())
        };
        let last = visits[visits.len() - 1].1;
        let mut visit = |record: VariantContext| -> HtsResult<()> {
            if record.getContig() == contig
                && record.getEnd() >= window.getStart()
                && record.getStart() <= last
            {
                emit_before(record.getStart(), active)?;
                active.push(record);
            }
            Ok(())
        };
        match &self.driving {
            DrivingVariants::Local(reader) => reader.visit(Some(window), visit)?,
            DrivingVariants::GenomicsDB(db) => {
                for stream in db.query(window) {
                    for item in stream.map_err(read_error)? {
                        visit(item.map_err(read_error)?)?;
                    }
                }
            }
        }
        emit_before(last + 1, active)
    }
}
