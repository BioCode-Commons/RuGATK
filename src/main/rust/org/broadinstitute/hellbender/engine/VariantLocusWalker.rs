//! GenotypeGVCFs driving records from a local GenomicsDB workspace or gVCF.
//! Intervals have already been sorted, resolved and merged by the caller.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    genomicsdb_export::GenomicsDBFeatureReader,
    genomicsdb_options::GenomicsDBOptions,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeader, VCFIteratorBuilder};
use std::path::Path;

#[path = "VariantLocusWalker/local.rs"]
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

    pub(crate) fn close(self) -> HtsResult<()> {
        match self.driving {
            DrivingVariants::GenomicsDB(_) => Ok(()),
            DrivingVariants::Local(reader) => reader.close(),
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
                return reader.traverseByVariantOwned(intervals, |vc, header| {
                    let contig = vc.getContig().to_owned();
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
        // A single interval and a full scan each open a given partition at
        // most once. Retain metadata only for repeated interval lookups.
        let mut cache = (intervals.len() > 1)
            .then(rugatk_genomicsdb::genomicsdb::query_metadata::QueryMetadataCache::default);
        for query in whole.chain(queries) {
            let (config, contig, lo, hi, previous) = query?;
            reference_blocks::visit(config, contig, lo, hi, bcf, cache.as_mut(), |record, header| {
                let (start, end, variant) = match record {
                    Record::Variant(vc) => (vc.getStart(), vc.getEnd(), Some(*vc)),
                    Record::Reference(span) => (span.start, span.end, None),
                };
                let chrom = variant.as_ref().map_or(contig, |vc| vc.getContig());
                if previous.is_some_and(|last| {
                    last.getContig() == chrom && last.getStart() <= end && last.getEnd() >= start
                }) {
                    return Ok(());
                }
                SimpleInterval::validatePositions(Some(chrom), start, end)
                    .map_err(|e| Failure(3, e.to_string()))?;
                // A gendb stream is bound to the requested contig.
                if chrom != contig {
                    let actual = chrom.to_owned();
                    return apply(Location { contig: &actual, start, end }, variant, header);
                }
                apply(Location { contig, start, end }, variant, header)
            })?;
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
