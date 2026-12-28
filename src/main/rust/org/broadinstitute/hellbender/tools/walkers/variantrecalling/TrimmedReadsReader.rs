//! Local indexed reads for HaplotypeBasedVariantRecaller, in input order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::FlowBasedArgumentCollection,
    flow_based_read_native::FlowBasedRead,
    flow_based_read_utils_native::{getReadGroupInfo, ReadGroupInfo},
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_walker_native::open_reader,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMFileHeader, SAMRecord, SAMSequenceDictionary, SamReader,
};
use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;
use std::{collections::HashMap, path::Path};

pub struct TrimmedRead {
    pub record: SAMRecord,
    flow: Option<(FlowBasedRead, usize)>,
}
impl TrimmedRead {
    pub(crate) fn untrimmed(record: SAMRecord) -> Self {
        Self { record, flow: None }
    }

    pub(crate) fn alignedFlow(&self) -> Option<(&FlowBasedRead, usize)> {
        self.flow.as_ref().map(|(f, offset)| (f, *offset))
    }

    pub fn flowKey(&self) -> Option<&[i32]> {
        self.flow.as_ref().map(|(f, _)| f.key.as_slice())
    }
    pub fn flowOffset(&self) -> Option<usize> {
        self.flow.as_ref().map(|(_, offset)| *offset)
    }
    pub fn flowProb(&self, flow: usize, hmer: usize) -> Option<f64> {
        let (f, _) = self.flow.as_ref()?;
        f.alignedProb(flow, hmer)
    }
}

type Filter<'a> = Box<dyn FnMut(&SAMRecord) -> HtsResult<bool> + 'a>;
pub struct TrimmedReadsReader<'a> {
    samReaders: Vec<FactorySamReader<'static>>,
    readFilter: Option<Filter<'a>>,
    fbArgs: FlowBasedArgumentCollection,
    groups: Vec<HashMap<String, ReadGroupInfo>>,
}
impl<'a> TrimmedReadsReader<'a> {
    pub fn new(readsFiles: &[String], referencePath: &Path) -> HtsResult<Self> {
        let mut samReaders = Vec::with_capacity(readsFiles.len());
        for path in readsFiles {
            // Validate all queried BAM rows. Delay tag materialization until after
            // the interval and read filters have selected an owned read to clip.
            let mut reader = open_reader(path, None, Some(referencePath), "STRICT", false)?;
            reader.prepare_packed_bam_queries();
            samReaders.push(reader);
        }
        let defaults = CommandLineArgumentParser::new(&[])
            .parseArguments(&[])
            .map_err(|e| Failure(1, e.to_string()))?;
        let fbArgs = FlowBasedArgumentCollection::parse(&defaults)?;
        Ok(Self {
            samReaders,
            readFilter: None,
            fbArgs,
            groups: (0..readsFiles.len()).map(|_| HashMap::new()).collect(),
        })
    }
    pub fn setReadFilter(&mut self, filter: impl FnMut(&SAMRecord) -> HtsResult<bool> + 'a) {
        self.readFilter = Some(Box::new(filter));
    }
    pub fn getHeader(&self, samReader: Option<usize>) -> HtsResult<&SAMFileHeader> {
        let index = samReader.unwrap_or(0);
        self.samReaders
            .get(index)
            .ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index: {index}, Size: {}", self.samReaders.len()),
                )
            })?
            .getFileHeader()
            .ok_or_else(|| exception("java.lang.NullPointerException", "missing SAM header"))
    }
    pub fn getSamSequenceDictionary(
        &self,
        samReader: Option<usize>,
    ) -> HtsResult<&SAMSequenceDictionary> {
        Ok(self.getHeader(samReader)?.getSequenceDictionary())
    }

    /// Each slot corresponds to the same input reader, including empty results.
    pub fn getReads(
        &mut self,
        span: &SimpleInterval,
        vcLoc: &SimpleInterval,
    ) -> HtsResult<Vec<Vec<TrimmedRead>>> {
        let mut readsByReader = Vec::with_capacity(self.samReaders.len());
        for (reader, groups) in self.samReaders.iter_mut().zip(&mut self.groups) {
            let mut reads = Vec::new();
            let mut iter = reader
                .queryOverlappingSequence(span.getContig(), span.getStart(), span.getEnd())
                .map_err(crate::queryname_sam::reader_error)?;
            for row in iter.by_ref() {
                let mut record = row.map_err(crate::queryname_sam::reader_error)?;
                if record.getReferenceName() != vcLoc.getContig()
                    || record.getAlignmentStart() > vcLoc.getStart()
                    || record.getAlignmentEnd().map_err(sam_error)? < vcLoc.getEnd()
                {
                    continue;
                }
                let group=record.getReadGroup().map_err(sam_error)?.ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getId()\" because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"))?;
                let pl = group.getPlatform().unwrap_or("");
                let flowPlatform = pl.eq_ignore_ascii_case("ULTIMA") || pl.contains("454");
                if let Some(filter) = self.readFilter.as_mut() {
                    if !filter(&record)? {
                        continue;
                    }
                }
                record
                    .tryGetBinaryAttributes()
                    .map_err(|e| exception(e.className(), e))?;
                ReadClipper::hardClipSoftClippedBases(&mut record)?;
                ReadClipper::hardClipToRegion(&mut record, span.getStart(), span.getEnd())?;
                if record.getReadUnmappedFlag() || record.getCigar().map_err(sam_error)?.isEmpty() {
                    continue;
                }
                let mut hasFlowTags = false;
                if flowPlatform {
                    for t in ["tp", "kr", "ti"] {
                        if record
                            .hasAttribute(t)
                            .map_err(|e| exception(e.className(), e))?
                        {
                            hasFlowTags = true;
                            break;
                        }
                    }
                }
                let flow = if hasFlowTags {
                    let rg = getReadGroupInfo(groups, &record, None)?;
                    let mut f = FlowBasedRead::default();
                    f.readFullFlowMatrix(&record, rg, &self.fbArgs)?;
                    let left = span
                        .getStart()
                        .saturating_sub(record.getAlignmentStart())
                        .max(0) as usize;
                    let right = record
                        .getAlignmentEnd()
                        .map_err(sam_error)?
                        .saturating_sub(span.getEnd())
                        .max(0) as usize;
                    let Some(offset) = f.applyAlignedBaseClipping(
                        record.getReadLength() as usize,
                        left,
                        right,
                        self.fbArgs.fillingValue,
                    )?
                    else {
                        continue;
                    };
                    Some((f, offset))
                } else {
                    None
                };
                reads.push(TrimmedRead { record, flow });
            }
            iter.close();
            readsByReader.push(reads);
        }
        Ok(readsByReader)
    }
}
