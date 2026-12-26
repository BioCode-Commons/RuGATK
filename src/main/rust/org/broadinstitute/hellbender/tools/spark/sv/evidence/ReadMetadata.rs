//! Per-partition and per-library statistics consumed by SV discovery.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{createFile, GATKSparkTool},
    spark_int_histogram::IntHistogram,
    sv_library_statistics::LibraryStatistics,
    sv_read_filter::SVReadFilter,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag};
use rupicard_jdk::java::lang::{double::floatToString, j_str::JStr};
use std::{
    collections::HashSet,
    io::{BufWriter, Write},
    sync::Arc,
};

const MIN_COVERAGE: f32 = 10.0;
const CDF_PREFIX: &str = "template size cumulative counts:";

struct LibraryRawStatistics {
    fragmentSizes: IntHistogram,
    nReads: i64,
    nBases: i64,
    totalBaseQuality: i64,
}
impl LibraryRawStatistics {
    fn new(maxTrackedFragmentLength: usize) -> Self {
        Self {
            fragmentSizes: IntHistogram::new(maxTrackedFragmentLength),
            nReads: 0,
            nBases: 0,
            totalBaseQuality: 0,
        }
    }
    fn addRead(
        &mut self,
        readLength: i32,
        summedQuals: i32,
        templateLength: i32,
        testable: bool,
    ) -> HtsResult<()> {
        self.nReads += 1;
        self.nBases += i64::from(readLength);
        self.totalBaseQuality += i64::from(summedQuals);
        if testable {
            self.fragmentSizes
                .addObservation(templateLength.wrapping_abs())?;
        }
        Ok(())
    }
    fn createLibraryStatistics(self, nRefBases: i64) -> LibraryStatistics {
        LibraryStatistics::new(
            self.fragmentSizes.getCDF(),
            self.nBases,
            self.nReads,
            self.totalBaseQuality,
            nRefBases,
        )
    }
}

#[derive(Default)]
struct PartitionStatistics {
    libraries: Vec<(Option<String>, LibraryRawStatistics)>,
    first: Option<(i32, i32)>,
    last: Option<(i32, i32)>,
}
impl PartitionStatistics {
    fn add(
        &mut self,
        read: &SAMRecord,
        header: &SAMFileHeader,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
    ) -> HtsResult<Option<i32>> {
        if !SVReadFilter::isMappedPrimary(read) {
            return Ok(None);
        }
        let group = read.getStringAttribute(SAMTag::RG).map_err(user)?;
        let library = header.getReadGroup(group).and_then(|rg| rg.getLibrary());
        let index = match self
            .libraries
            .iter()
            .position(|(name, _)| name.as_deref() == library)
        {
            Some(index) => index,
            None => {
                self.libraries.push((
                    library.map(str::to_owned),
                    LibraryRawStatistics::new(maxTrackedFragmentLength),
                ));
                self.libraries.len() - 1
            }
        };
        let aligned = read
            .getCigar()
            .map_err(user)?
            .getCigarElements()
            .iter()
            .filter(|e| e.getOperator().isAlignment())
            .fold(0i32, |n, e| n.wrapping_add(e.getLength()));
        let testable = filter.isTemplateLenTestable(read, aligned)?;
        let qualities = read
            .getBaseQualities()
            .unwrap_or_default()
            .iter()
            .fold(0i32, |n, &q| n.wrapping_add(i32::from(q as i8)));
        self.libraries[index].1.addRead(
            aligned,
            qualities,
            read.getInferredInsertSize(),
            testable,
        )?;
        let contig = header.getSequenceIndex(read.getReferenceName());
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(user)?.wrapping_add(1);
        self.first.get_or_insert((contig, start));
        self.last = Some((contig, end));
        Ok(Some(aligned))
    }
}

pub(crate) struct ReadMetadata {
    pub(crate) header: Arc<SAMFileHeader>,
    pub(crate) crossContigsToIgnore: HashSet<i32>,
    pub(crate) avgReadLen: i32,
    nReads: i64,
    pub(crate) coverage: f32,
    meanBaseQuality: f32,
    first: (i32, i32),
    last: (i32, i32),
    pub(crate) libraries: Vec<(Option<String>, LibraryStatistics)>,
}

fn bucket(name: Option<&str>, capacity: usize) -> usize {
    let code = name.map_or(0, |s| JStr::from(s).hashCode() as u32);
    ((code ^ (code >> 16)) as usize) & (capacity - 1)
}

impl ReadMetadata {
    pub(crate) fn withReads(
        ctx: GATKSparkTool,
        filter: &SVReadFilter,
        maxTrackedFragmentLength: usize,
        crossContigsToIgnore: HashSet<i32>,
        mut retain: impl FnMut(SAMRecord, Option<i32>) -> HtsResult<()>,
    ) -> HtsResult<Self> {
        let reads = ctx.reads.ok_or("Missing reads")?;
        let header = reads.sharedHeader();
        let mut partition = PartitionStatistics::default();
        reads.forEachOwnedRead(vec![], ctx.intervals.as_deref(), ctx.unmapped, |read| {
            let aligned = partition.add(&read, &header, filter, maxTrackedFragmentLength)?;
            retain(read, aligned)
        })?;
        let nReads = partition
            .libraries
            .iter()
            .map(|(_, s)| s.nReads)
            .sum::<i64>();
        if nReads == 0 {
            return Err(Failure(
                3,
                "java.lang.ArithmeticException: / by zero".into(),
            ));
        }
        let nReadBases = partition
            .libraries
            .iter()
            .map(|(_, s)| s.nBases)
            .sum::<i64>();
        let nRefBases = header.getSequenceDictionary().getReferenceLength();
        let totalBaseQuals = partition
            .libraries
            .iter()
            .map(|(_, s)| s.totalBaseQuality)
            .sum::<i64>();
        let coverage = (nReadBases as f32 / nRefBases as f32).max(MIN_COVERAGE);
        let meanBaseQuality = totalBaseQuals as f32 / nReadBases as f32;
        // Preserve HashMap encounter order through the default map used
        // for accumulation and the explicitly sized final statistics map.
        let n = partition.libraries.len();
        let capacity = (n * 4 / 3 + 1).next_power_of_two();
        let defaultCapacity = (n * 4).div_ceil(3).next_power_of_two().max(16);
        partition
            .libraries
            .sort_by_key(|(name, _)| bucket(name.as_deref(), defaultCapacity));
        partition
            .libraries
            .sort_by_key(|(name, _)| bucket(name.as_deref(), capacity));
        let libraries = partition
            .libraries
            .into_iter()
            .map(|(key, stats)| (key, stats.createLibraryStatistics(nRefBases)))
            .collect();
        Ok(Self {
            header,
            crossContigsToIgnore,
            avgReadLen: (nReadBases / nReads) as i32,
            nReads,
            coverage,
            meanBaseQuality,
            first: partition.first.unwrap_or((i32::MAX, -1)),
            last: partition.last.unwrap_or((i32::MAX, -1)),
            libraries,
        })
    }
    pub(crate) fn getContigID(&self, name: &str) -> HtsResult<i32> {
        let id = self.header.getSequenceIndex(name);
        if id < 0 {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such contig name: {name}")));
        }
        Ok(id)
    }
    pub(crate) fn getLibraryIndex(&self, read: &SAMRecord) -> HtsResult<usize> {
        let name=match read.getStringAttribute(SAMTag::RG).map_err(user)? {
            None=>None,
            Some(group)=>self.header.getReadGroup(group).ok_or_else(||Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such read group in header: {group}")))?.getLibrary()
        };
        self.libraries.iter().position(|(n,_)|n.as_deref()==name).ok_or_else(||Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: No such library: {}",name.unwrap_or("null"))))
    }
    pub(crate) fn writeMetadata(&self, path: &str) -> HtsResult<()> {
        let mut output = BufWriter::new(createFile(path)?);
        self.render(&mut output).and_then(|_|output.flush()).map_err(|_|Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Can't write metadata file.".into()))
    }
    fn render(&self, out: &mut impl Write) -> std::io::Result<()> {
        writeln!(out, "#reads:\t{}", self.nReads)?;
        writeln!(out, "#partitions:\t1")?;
        writeln!(out, "max reads/partition:\t{}", self.nReads)?;
        writeln!(out, "coverage:\t{}", floatToString(self.coverage))?;
        writeln!(out, "meanQ:\t{}", floatToString(self.meanBaseQuality))?;
        writeln!(out, "\nLibrary Statistics")?;
        for (name, s) in &self.libraries {
            writeln!(
                out,
                "{}:\t{}-{}+{}\t{}\t{}\t{}\t{}",
                name.as_deref().unwrap_or("NoGroup"),
                s.median,
                floatToString(s.negativeMAD),
                floatToString(s.positiveMAD),
                floatToString(s.coverage),
                floatToString(s.meanBaseQuality),
                s.nReads,
                floatToString(s.readStartFrequency)
            )?;
            write!(out, "{CDF_PREFIX}")?;
            for &fraction in &s.fragmentSizeCDF.cdfFractions {
                // The JVM chooses Math.round(float), including NaN -> 0.
                let count = (fraction * s.fragmentSizeCDF.nCounts as f32).round() as i32;
                write!(out, "\t{count}")?;
            }
            writeln!(out)?;
        }
        writeln!(out, "\nPartition Boundaries")?;
        writeln!(
            out,
            "0\t{}\t{}\t{}\t{}",
            self.first.0, self.first.1, self.last.0, self.last.1
        )?;
        writeln!(out, "contigs map:")?;
        for (i, record) in self
            .header
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .enumerate()
        {
            writeln!(out, "{i}:{}", record.getSequenceName().unwrap_or("null"))?;
        }
        Ok(())
    }
}
