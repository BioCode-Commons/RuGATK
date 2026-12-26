//! DepthOfCoverage files. Header cell order and cumulative and interval
//! quantile definitions intentionally follow the two upstream output paths.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    base_utils::BASES_EXTENDED,
    coverage_utils::{getPctBasesAbove, getQuantile, PartitionCounts},
    depth_of_coverage_stats::DepthOfCoverageStats,
    doc_output_type::{Aggregation, DoCOutputType, FileType, Partition},
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{BufWriter, Write},
};

#[derive(Clone, Copy)]
pub(crate) enum DEPTH_OF_COVERAGE_OUTPUT_FORMAT {
    TABLE, CSV,
}

// DecimalFormat("0.0"/"0.00", HALF_UP) for nonnegative read counts,
// percentages and averages. Round the exact binary fraction once.
fn decimal(value: f64, places: usize) -> String {
    if value.is_nan() {
        return "NaN".into();
    }
    if value.is_infinite() {
        return "∞".into();
    }
    let bits = value.to_bits();
    let scale = if places == 2 {100_u128} else {10};
    let exponent = (bits >> 52) as u32 & 2047;
    let significand = (bits & ((1_u64 << 52) - 1)) | (1_u64 << 52);
    let scaled = u128::from(significand) * scale;
    let rounded = if exponent >= 1075 {
        scaled << (exponent - 1075)
    } else if exponent < 950 {
        0
    } else {
        let shift = 1075 - exponent;
        (scaled + (1_u128 << (shift - 1))) >> shift
    };
    format!("{}.{:0places$}", rounded / scale, rounded % scale)
}

fn outputError(error: std::io::Error) -> Failure {
    exception("org.broadinstitute.hellbender.exceptions.GATKException", error)
}

struct SimpleCSVWriterWrapperWithHeader {
    out: Option<BufWriter<File>>,
    separator: u8,
    line: Vec<u8>,
    columns: usize,
}

impl SimpleCSVWriterWrapperWithHeader {
    fn getOutputStream(path: String, separator: u8) -> HtsResult<Self> {
        let spec = HtsPath::new(&path).map_err(user)?;
        let local = spec.toPath().map_err(user)?;
        let file = File::create(local).map_err(|err| {
            let reason = if err.kind() == std::io::ErrorKind::NotFound {
                String::new()
            } else {
                let text = err.to_string();
                format!(": {}", text.split(" (os error ").next().unwrap_or(&text))
            };
            user(format!("Couldn't create output file, encountered exception: {}{reason}", local.display()))
        })?;
        Ok(Self {
            out: Some(BufWriter::with_capacity(8192, file)),
            separator,
            line: Vec::with_capacity(8192),
            columns: 0,
        })
    }

    fn addHeaderLine(&mut self, cells: Vec<String>) -> HtsResult<()> {
        self.columns = cells.len();
        self.writeLine(&cells)?;
        let mut headings = HashSet::new();
        if !cells.iter().all(|s| headings.insert(s)) {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Only allow unique column headings",
            ));
        }
        Ok(())
    }

    fn writeLine(&mut self, cells: &[String]) -> HtsResult<()> {
        if cells.len() != self.columns {
            return Err(incompleteLine());
        }
        for (i, value) in cells.iter().enumerate() {
            if i != 0 { self.line.push(self.separator); }
            if value.bytes().any(|b| b == self.separator || matches!(b, b'"' | b'\n' | b'\r')) {
                self.line.push(b'"');
                for b in value.bytes() {
                    self.line.push(b);
                    if b == b'"' { self.line.push(b); }
                }
                self.line.push(b'"');
            } else {
                self.line.extend_from_slice(value.as_bytes());
            }
        }
        self.buildAndWriteLine()
    }

    fn buildAndWriteLine(&mut self) -> HtsResult<()> {
        self.line.push(b'\n');
        // Files.newBufferedWriter and its encoder both have an 8192 byte
        // window on ASCII coverage tables. Incomplete traversals do not
        // call the writer's close method.
        if self.line.len() >= 8192 {
            let end = self.line.len() / 8192 * 8192;
            let out = self.out.as_mut().expect("open output");
            for block in self.line[..end].chunks_exact(8192) {
                out.write_all(&block[..8191]).map_err(outputError)?;
                out.write_all(&block[8191..]).map_err(outputError)?;
            }
            self.line.drain(..end);
        }
        Ok(())
    }

    fn close(&mut self) -> HtsResult<()> {
        if let Some(mut out) = self.out.take() {
            out.write_all(&self.line).and_then(|_| out.flush()).map_err(outputError)?;
        }
        Ok(())
    }
}

impl Drop for SimpleCSVWriterWrapperWithHeader {
    fn drop(&mut self) {
        if let Some(out) = self.out.take() {
            let _ = out.into_parts();
        }
    }
}

fn incompleteLine() -> Failure {
    exception("java.lang.IllegalStateException",
        "Attempted to construct an incomplete line, make sure all columns are filled")
}

pub(crate) struct CoverageOutputWriter {
    outputs: BTreeMap<DoCOutputType, SimpleCSVWriterWrapperWithHeader>,
    printBaseCounts: bool,
    coverageThresholds: Vec<i32>,
}

const LOCUS: DoCOutputType = DoCOutputType {
    partition: None, aggregation: Aggregation::locus, fileType: FileType::summary,
};

impl CoverageOutputWriter {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        format: DEPTH_OF_COVERAGE_OUTPUT_FORMAT,
        partitions: &[Partition], base: &str, genes: bool, printBaseCounts: bool,
        omitDepthOutput: bool, omitIntervals: bool, omitSampleSummary: bool,
        omitLocusTable: bool, coverageThresholds: Vec<i32>,
    ) -> HtsResult<Self> {
        let separator = match format {
            DEPTH_OF_COVERAGE_OUTPUT_FORMAT::CSV => b',',
            DEPTH_OF_COVERAGE_OUTPUT_FORMAT::TABLE => b'\t',
        };
        let mut outputs = BTreeMap::new();
        let mut open = |key: DoCOutputType| -> HtsResult<()> {
            let stream = SimpleCSVWriterWrapperWithHeader::getOutputStream(key.getFilePath(base),separator)?;
            outputs.insert(key,stream);
            Ok(())
        };
        if !omitDepthOutput { open(LOCUS)?; }
        for (enabled, aggregation, types) in [
            (!omitIntervals, Aggregation::interval, [FileType::summary, FileType::statistics]),
            (genes, Aggregation::gene, [FileType::summary, FileType::statistics]),
            (!omitSampleSummary, Aggregation::cumulative, [FileType::summary, FileType::statistics]),
            (!omitLocusTable, Aggregation::cumulative, [FileType::coverage_counts, FileType::coverage_proportions]),
        ] {
            if !enabled { continue; }
            for &p in partitions {
                if aggregation == Aggregation::gene && p != Partition::sample { continue; }
                for fileType in types {
                    open(DoCOutputType { partition: Some(p), aggregation, fileType })?;
                }
            }
        }
        Ok(Self { outputs, printBaseCounts, coverageThresholds })
    }

    pub(crate) fn writeCoverageOutputHeaders(&mut self, partitions: &[PartitionCounts]) -> HtsResult<()> {
        if let Some(out) = self.outputs.get_mut(&LOCUS) {
            let mut columns = vec!["Locus".into(), "Total_Depth".into()];
            for p in partitions { columns.push(format!("Average_Depth_{:?}", p.partition)); }
            for p in partitions {
                for name in &p.names {
                    columns.push(format!("Depth_for_{name}"));
                    if self.printBaseCounts { columns.push(format!("{name}_base_counts")); }
                }
            }
            out.addHeaderLine(columns)?;
        }
        for (aggregation,label) in [(Aggregation::gene,"Gene"),(Aggregation::interval,"Target")] {
            for p in partitions {
                let key = DoCOutputType {
                    partition: Some(p.partition), aggregation, fileType: FileType::summary,
                };
                let Some(out) = self.outputs.get_mut(&key) else { continue };
                let mut cols = vec![label.to_owned(),"total_coverage".into(),"average_coverage".into()];
                for s in &p.names {
                    for suffix in ["_total_cvg","_mean_cvg","_granular_Q1","_granular_median","_granular_Q3"] {
                        cols.push(format!("{s}{suffix}"));
                    }
                    for limit in &self.coverageThresholds { cols.push(format!("{s}_%_above_{limit}")); }
                }
                out.addHeaderLine(cols)?;
            }
        }
        Ok(())
    }

    pub(crate) fn writePerLocusDepthSummary(
        &mut self, contig: &str, position: i32, partitions: &[PartitionCounts], deletions: bool,
    ) -> HtsResult<()> {
        let Some(out) = self.outputs.get_mut(&LOCUS) else { return Ok(()) };
        let sep = char::from(out.separator);
        let depth = partitions[0].counts.iter().fold(0_i32, |dp,c| dp.wrapping_add(c.total(true)));
        let line = &mut out.line;
        write!(line,"{contig}:{position}{sep}{depth}").map_err(outputError)?;
        for p in partitions {
            let samples = p.names.len();
            if samples == 1 {
                write!(line,"{sep}{depth}.00").map_err(outputError)?;
            } else {
                let average = decimal(f64::from(depth) / samples as f64, 2);
                write!(line,"{sep}{average}").map_err(outputError)?;
            }
        }
        for p in partitions {
            for counts in &p.counts {
                write!(line,"{sep}{}",counts.total(true)).map_err(outputError)?;
                if self.printBaseCounts {
                    line.push(out.separator);
                    for (i, &base) in BASES_EXTENDED.iter().enumerate() {
                        if i == 5 && !deletions { break; }
                        write!(line,"{}:{}",char::from(base),counts.0[i]).map_err(outputError)?;
                        if i < 5 { line.push(b' '); }
                    }
                }
            }
        }
        out.buildAndWriteLine()
    }

    pub(crate) fn writePerIntervalDepthInformation(
        &mut self, id: &str, stats: &DepthOfCoverageStats, p: &PartitionCounts, aggregation: Aggregation,
    ) -> HtsResult<()> {
        let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition: Some(p.partition), aggregation, fileType: FileType::summary,
        }) else { return Ok(()) };
        let mut cells = vec![id.to_owned(), stats.getTotalCoverage().to_string(),
            decimal(stats.getTotalMeanCoverage(),2)];
        let ends = stats.getEndpoints();
        for i in 0..p.names.len() {
            let histogram = &stats.getHistograms()[i];
            cells.push(stats.getTotals()[i].to_string());
            cells.push(decimal(stats.getMeans(i),2));
            for q in [0.25,0.5,0.75] {
                let bin = getQuantile(histogram,q);
                cells.push(if let Some(v) = ends.get(bin) {
                    v.to_string()
                } else {
                    format!(">{}",ends[ends.len()-1])
                });
            }
            for &t in &self.coverageThresholds {
                cells.push(decimal(getPctBasesAbove(histogram,stats.value2bin(t)),1));
            }
        }
        out.writeLine(&cells)
    }

    pub(crate) fn writeOutputIntervalStatistics(
        &mut self, partition: Partition, table: &[Vec<i32>], cutoffs: &[i32], aggregation: Aggregation,
    ) -> HtsResult<()> {
        let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition: Some(partition), aggregation, fileType: FileType::statistics,
        }) else { return Ok(()) };
        // printIntervalTable derives the number of bins from the first row.
        // With no sample in the read header the upstream traversal fails
        // here, before writing the column names or closing its streams.
        if table.is_empty() {
            return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0"));
        }
        let mut columns = vec!["Number_of_sources".into(),"depth>=0".into()];
        columns.extend(cutoffs.iter().map(|n|format!("depth>={n}")));
        out.addHeaderLine(columns)?;
        for (i,row) in table.iter().enumerate() {
            let mut cells = vec![format!("At_least_{}_samples",i+1)];
            cells.extend(row.iter().map(i32::to_string));
            out.writeLine(&cells)?;
        }
        Ok(())
    }

    pub(crate) fn writeCumulativeOutputSummaryFiles(
        &mut self, stats: &DepthOfCoverageStats, p: &PartitionCounts,
    ) -> HtsResult<()> {
        let partition = Some(p.partition);
        let aggregation = Aggregation::cumulative;
        let ends = stats.getEndpoints();
        let last = ends.len() - 1;
        if let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition, aggregation, fileType: FileType::statistics,
        }) {
            let mut columns = vec!["Source_of_reads".into(),format!("from_0_to_{})",ends[0])];
            for pair in ends.windows(2) {
                columns.push(format!("from_{}_to_{})",pair[0],pair[1]));
            }
            columns.push(format!("from_{}_to_inf",ends[last]));
            out.addHeaderLine(columns)?;
            for (i,name) in p.names.iter().enumerate() {
                let mut cells = vec![format!("sample_{name}")];
                cells.extend(stats.getHistograms()[i].iter().map(i64::to_string));
                out.writeLine(&cells)?;
            }
        }
        if let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition, aggregation, fileType: FileType::summary,
        }) {
            let mut columns: Vec<String> = [
                "sample_id", "total", "mean", "granular_third_quartile",
                "granular_median", "granular_first_quartile"
            ].into_iter().map(str::to_owned).collect();
            columns.extend(self.coverageThresholds.iter().map(|v|format!("%_bases_above_{v}")));
            let n = columns.len();
            out.addHeaderLine(columns)?;
            if p.nullIdentifier { return Err(incompleteLine()); }
            for (i,name) in p.names.iter().enumerate() {
                let histogram = &stats.getHistograms()[i];
                let mut cells = vec![name.clone(),stats.getTotals()[i].to_string(),
                    decimal(stats.getMeans(i),2)];
                for q in [0.75,0.5,0.25] {
                    cells.push(ends[getQuantile(histogram,q).min(last)].to_string());
                }
                for &t in &self.coverageThresholds {
                    cells.push(decimal(getPctBasesAbove(histogram,stats.value2bin(t)),1));
                }
                out.writeLine(&cells)?;
            }
            let mut cells = vec!["Total".into(),stats.getTotalCoverage().to_string(),
                decimal(stats.getTotalMeanCoverage(),2)];
            cells.resize(n, "N/A".to_owned());
            out.writeLine(&cells)?;
        }
        Ok(())
    }

    pub(crate) fn writePerLocusCumulativeCoverageMetrics(
        &mut self, stats: &DepthOfCoverageStats, p: &PartitionCounts,
    ) -> HtsResult<()> {
        let partition = Some(p.partition);
        let aggregation = Aggregation::cumulative;
        let heading = if p.partition==Partition::readgroup {
            "read_group".into()
        } else {
            format!("{:?}",p.partition)
        };
        let mut columns = vec![heading,"gte_0".into()];
        columns.extend(stats.getEndpoints().iter().map(|v| format!("gte_{v}")));
        if let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition, aggregation, fileType: FileType::coverage_counts,
        }) {
            out.addHeaderLine(columns.clone())?;
            for (i,row) in stats.getLocusCounts().iter().enumerate() {
                let mut cells = vec![format!("NSamples_{}",i+1)];
                cells.extend(row.iter().map(i64::to_string));
                out.writeLine(&cells)?;
            }
        }
        if let Some(out) = self.outputs.get_mut(&DoCOutputType {
            partition, aggregation, fileType: FileType::coverage_proportions,
        }) {
            out.addHeaderLine(columns)?;
            if p.nullIdentifier { return Err(incompleteLine()); }
            for (i,name) in p.names.iter().enumerate() {
                let mut cells = vec![name.clone()];
                cells.extend(stats.getCoverageProportions(i).into_iter().map(|n|decimal(n,2)));
                out.writeLine(&cells)?;
            }
        }
        Ok(())
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        for writer in self.outputs.values_mut() {
            writer.close()?;
        }
        Ok(())
    }
}
