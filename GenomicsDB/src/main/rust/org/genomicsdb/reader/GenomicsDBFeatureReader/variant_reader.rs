//! Adapt the existing bounded GenomicsDB stream to RuHTSJDK's VCFReader.
#![allow(non_snake_case)]
use super::GenomicsDBFeatureReader;
use crate::{genomicsdb_query_stream::GenomicsDBQueryStream, simple_interval::SimpleInterval};
use rugatk_genomicsdb::genomicsdb::query_variants::ExportConfiguration;
use ruhtsjdk::htsjdk::{
    samtools::util::CloseableIterator,
    tribble::CloseableTribbleIterator,
    variant::{
        variantcontext::{Allele, GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder},
        vcf::{VCFHeader, VCFIterator, VCFIteratorBuilder, VCFReader},
    },
};
use std::{io, sync::Arc};

fn invalid(error: impl ToString) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error.to_string())
}

/// BroadCombinedGVCFOperator's produce_GT_field=false replaces called
/// alleles with no-calls while retaining ploidy, phase and all other fields.
/// The complete RuHTSJDK contexts retain INFO and every FORMAT annotation.
fn no_call_genotypes(variant: VariantContext) -> io::Result<VariantContext> {
    let mut genotypes = Vec::new();
    for genotype in variant.getGenotypes().iterator().map_err(invalid)? {
        let mut builder = GenotypeBuilder::fromGenotype(genotype);
        builder.alleles(vec![Allele::NO_CALL; genotype.getAlleles().len()]);
        genotypes.push(Arc::new(builder.make()));
    }
    let mut builder = VariantContextBuilder::fromVariant(&variant);
    builder.genotypes(GenotypesContext::fromGenotypes(genotypes));
    builder.make().map_err(invalid)
}

struct Plan {
    config: ExportConfiguration,
    contig: String,
    start: i64,
    end: i64,
}

pub(super) struct Reader {
    source: GenomicsDBFeatureReader,
    header: VCFHeader,
    closed: bool,
}

impl Reader {
    pub(super) fn new(source: GenomicsDBFeatureReader) -> io::Result<Self> {
        let mut stream = VCFIteratorBuilder::new().open(source.headerStream()?)?;
        let header = stream.getHeader().clone();
        stream.close();
        Ok(Self { source, header, closed: false })
    }

    fn cursor(&self, interval: Option<&SimpleInterval>) -> io::Result<Cursor> {
        if self.closed { return Err(invalid("GenomicsDB reader is closed")); }
        let plans = match interval {
            Some(interval) => self.source.partitions_for(interval).map(|(config, contig, start, end)| Plan {
                config: config.clone(), contig: contig.to_owned(), start: start.into(), end: end.into(),
            }).collect::<Vec<_>>(),
            None => self.source.whole_partitions().map(|(config, range)| {
                let range = range.ok_or_else(|| invalid("Expected a GenomicsDB contig partition"))?;
                Ok(Plan { config: config.clone(), contig: range.getContig().to_owned(),
                    start: range.getStart().into(), end: range.getEnd().into() })
            }).collect::<io::Result<Vec<_>>>()?,
        };
        Ok(Cursor { plans: plans.into_iter(), current: None, pending: None,
            bcf: self.source.bcf, produce_gt: self.source.produce_gt })
    }
}

impl VCFReader for Reader {
    fn getHeader(&self) -> &VCFHeader { &self.header }
    fn isQueryable(&mut self) -> io::Result<bool> { Ok(!self.closed) }
    fn query(&mut self, chrom: &str, start: i32, end: i32)
        -> io::Result<Box<dyn CloseableTribbleIterator<VariantContext> + '_>>
    {
        let interval = SimpleInterval::new(Some(chrom), start, end).map_err(invalid)?;
        Ok(Box::new(self.cursor(Some(&interval))?))
    }
    fn iterator(&mut self) -> io::Result<Box<dyn CloseableTribbleIterator<VariantContext> + '_>> {
        Ok(Box::new(self.cursor(None)?))
    }
    fn close(&mut self) -> io::Result<()> { self.closed = true; Ok(()) }
}

struct Cursor {
    plans: std::vec::IntoIter<Plan>,
    current: Option<Box<dyn VCFIterator>>,
    pending: Option<io::Result<VariantContext>>,
    bcf: bool,
    produce_gt: bool,
}

impl Cursor {
    fn advance(&mut self) -> Option<io::Result<VariantContext>> {
        loop {
            if let Some(current) = &mut self.current {
                if let Some(row) = current.next() {
                    let result = if self.bcf && !self.produce_gt {
                        row.and_then(no_call_genotypes)
                    } else {
                        row
                    };
                    if result.is_err() { self.close(); }
                    return Some(result);
                }
                current.close();
                self.current = None;
            }
            let plan = self.plans.next()?;
            // VCF must keep the raw sample column order through the lazy
            // decoder. The BCF codec instead returns decoded genotypes.
            let stream = GenomicsDBQueryStream::open_with_gt(&plan.config,
                Some((&plan.contig, plan.start, plan.end)), self.bcf, self.produce_gt || self.bcf)
                .and_then(|stream| VCFIteratorBuilder::new().open(stream));
            match stream {
                Ok(current) => self.current = Some(current),
                Err(error) => { self.close(); return Some(Err(error)); }
            }
        }
    }
}

impl Iterator for Cursor {
    type Item = io::Result<VariantContext>;
    fn next(&mut self) -> Option<Self::Item> { self.pending.take().or_else(|| self.advance()) }
}
impl CloseableIterator for Cursor {
    fn hasNext(&mut self) -> bool {
        if self.pending.is_none() { self.pending = self.advance(); }
        self.pending.is_some()
    }
    fn close(&mut self) {
        if let Some(mut current) = self.current.take() { current.close(); }
        self.pending = None;
        self.plans = Vec::new().into_iter();
    }
}
impl Drop for Cursor { fn drop(&mut self) { self.close(); } }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_export_no_calls_keep_ploidy_phase_and_annotations() {
        let a = Allele::create(b"A", true).unwrap();
        let c = Allele::create(b"C", false).unwrap();
        let mut diploid = GenotypeBuilder::new();
        diploid.name("diploid").alleles(vec![a.clone(), c.clone()]).phased(true)
            .DP(10).GQ(50).AD(vec![8,2]).PL(vec![100,0,100]);
        let mut haploid = GenotypeBuilder::new();
        haploid.name("haploid").alleles(vec![c.clone()]).DP(7).PL(vec![90,0]);
        let mut builder = VariantContextBuilder::withLocation("test", "test", 10, 10, vec![a,c]);
        builder.attribute("RAW_MQ", "12.75");
        builder.genotypes(GenotypesContext::fromGenotypes(vec![Arc::new(diploid.make()), Arc::new(haploid.make())]));
        let original = builder.make().unwrap();
        let masked = no_call_genotypes(original.clone()).unwrap();
        assert_eq!(masked.getAttributeAsString("RAW_MQ", None), original.getAttributeAsString("RAW_MQ", None));
        for (before, after) in original.getGenotypes().iterator().unwrap().zip(masked.getGenotypes().iterator().unwrap()) {
            assert_eq!(after.getPloidy(), before.getPloidy());
            assert_eq!(after.isPhased(), before.isPhased());
            assert!(after.getAlleles().iter().all(Allele::isNoCall));
            assert_eq!(after.getDP(), before.getDP());
            assert_eq!(after.getGQ(), before.getGQ());
            assert_eq!(after.getAD(), before.getAD());
            assert_eq!(after.getPL(), before.getPL());
        }
    }
}
