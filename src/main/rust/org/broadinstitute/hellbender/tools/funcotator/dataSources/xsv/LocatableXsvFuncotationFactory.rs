//! Indexed, tab-delimited local annotation sources on the variant reference build.
//! A single selected feature applies to every alternate allele and transcript.
use super::{
    table::{Format, TableFuncotation},
    unsupported, user, HtsResult, VC,
};
use crate::xsv_codec_native::XsvLocatableTableCodec;
use ruhtsjdk::htsjdk::tribble::index::{Index, IndexFactory, LoadedIndex};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom},
    path::PathBuf,
};

pub(in crate::funcotate_segments) struct Config {
    pub name: String,
    pub version: String,
    pub file: PathBuf,
    pub properties: Vec<u8>,
}

struct Row {
    start: i32,
    end: i32,
    annotation: TableFuncotation,
}

pub(in crate::funcotate_segments) struct LocatableXsvFuncotationFactory {
    info: String,
    columns: Vec<String>,
    input: File,
    index: LoadedIndex,
    codec: XsvLocatableTableCodec,
    overrides: BTreeMap<String, String>,
    excluded: HashSet<String>,
    format: Format,
    empty: TableFuncotation,
    contig: String,
    low: i32,
    high: i32,
    current_end: i32,
    rows: Vec<Row>,
    cursor: usize,
}

impl LocatableXsvFuncotationFactory {
    pub(in crate::funcotate_segments) fn new(
        config: Config,
        overrides: &BTreeMap<String, String>,
        excluded: &HashSet<&str>,
        format: Format,
    ) -> HtsResult<Self> {
        let mut input = File::open(&config.file).map_err(user)?;
        let codec = XsvLocatableTableCodec::readDataSourceHeader(
            &mut BufReader::new(&mut input).lines(),
            &config.name,
            &config.properties,
        )?;
        let columns = Self::setSupportedFuncotationFields(&codec)?;
        let index =
            IndexFactory::loadIndex(&format!("{}.idx", config.file.display())).map_err(user)?;
        // The upstream incompatible-feature return is before annotation overrides.
        let empty = TableFuncotation::create(
            &columns,
            &vec![""; columns.len()],
            &BTreeMap::new(),
            excluded,
            format,
        );
        Ok(Self {
            info: format!("{} {}", config.name, config.version),
            columns,
            input,
            index,
            codec,
            overrides: overrides.clone(),
            excluded: excluded.iter().map(|s| (*s).to_owned()).collect(),
            format,
            empty,
            contig: String::new(),
            low: 1,
            high: 0,
            current_end: 0,
            rows: Vec::new(),
            cursor: 0,
        })
    }

    fn setSupportedFuncotationFields(codec: &XsvLocatableTableCodec) -> HtsResult<Vec<String>> {
        let names = codec
            .getHeaderWithoutLocationColumns()
            .iter()
            .map(|name| name.to_rust_string().map_err(user))
            .collect::<HtsResult<Vec<_>>>()?;
        if names.is_empty() {
            return Err(unsupported(
                "expected at least one locatableXSV annotation column",
            ));
        }
        Ok(names)
    }
    pub(in crate::funcotate_segments) fn getInfoString(&self) -> &str {
        &self.info
    }
    pub(in crate::funcotate_segments) fn getSupportedFuncotationFields(&self) -> &[String] {
        &self.columns
    }

    fn queryFeaturesFromFeatureContext(&mut self, contig: &str, lo: i32, hi: i32) -> HtsResult<()> {
        self.contig.clear();
        self.contig.push_str(contig);
        self.low = lo;
        self.high = hi;
        self.rows.clear();
        self.cursor = 0;
        if !self.index.containsChromosome(contig) {
            return Ok(());
        }
        let excluded = self.excluded.iter().map(String::as_str).collect();
        let mut previous = 0;
        let mut raw = String::new();
        for block in self.index.getBlocks(contig, lo - 1, hi).map_err(user)? {
            let start = u64::try_from(block.getStartPosition())
                .map_err(user)?
                .max(previous);
            let end = u64::try_from(block.getEndPosition()).map_err(user)?;
            if end <= start {
                continue;
            }
            previous = end;
            self.input.seek(SeekFrom::Start(start)).map_err(user)?;
            let mut reader = BufReader::new((&mut self.input).take(end - start));
            loop {
                raw.clear();
                if reader.read_line(&mut raw).map_err(user)? == 0 {
                    break;
                }
                let Some(feature) = self
                    .codec
                    .decodeFeature(raw.trim_end_matches(['\r', '\n']))?
                else {
                    continue;
                };
                if feature.getContig() != contig || feature.getEnd() < lo {
                    continue;
                }
                if feature.getStart() > hi {
                    break;
                }
                let annotation = TableFuncotation::create(
                    &self.columns,
                    feature.getValuesWithoutLocationColumns(),
                    &self.overrides,
                    &excluded,
                    self.format,
                );
                self.rows.push(Row {
                    start: feature.getStart(),
                    end: feature.getEnd(),
                    annotation,
                });
            }
        }
        Ok(())
    }

    pub(in crate::funcotate_segments) fn createFuncotationsOnVariant(
        &mut self,
        variant: &VC,
        lookahead: i32,
    ) -> HtsResult<()> {
        let start = variant.getStart();
        let end = variant.getEnd();
        if self.contig != variant.getContig() || start < self.low || end > self.high {
            self.queryFeaturesFromFeatureContext(
                variant.getContig(),
                start,
                end.saturating_add(lookahead),
            )?;
        }
        // Drop expired intervals in file order. The first overlapping interval,
        // even if it precedes a shorter interval, is the one used by GATK.
        self.low = start;
        self.current_end = end;
        while self.rows.get(self.cursor).is_some_and(|r| r.end < start) {
            self.cursor += 1;
        }
        Ok(())
    }
    pub(in crate::funcotate_segments) fn annotation(&self) -> &TableFuncotation {
        self.rows
            .get(self.cursor)
            .filter(|r| r.start <= self.current_end)
            .map_or(&self.empty, |r| &r.annotation)
    }
}
