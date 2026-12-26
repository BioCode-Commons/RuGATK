//! Container, slice and block metadata. No reference or read decoding is required.
use super::{exception, HtsPath, HtsResult, IOPath, IO, RUNTIME};
use crate::cram_issue8768_analyzer::{encode_id, file_error};
use ruhtsjdk::htsjdk::samtools::cram::{
    build::CramIO,
    encoding::{CRAMEncoding, EncodingFactory, FactoryEncoding},
    io::{CountingInputStream, CramInput, InputStreamUtils, ITF8},
    structure::{
        CompressionHeader, Container, CramHeader, DataSeries, DataSeriesType,
        EncodingDescriptor, EncodingID, ReadTag, Slice,
    },
};
use std::{collections::BTreeMap, fs::File, io::{self, BufReader, Write}};

type SeriesById = BTreeMap<i32, DataSeries>;

#[derive(Default)]
struct CRAMAnalyzer {
    // LinkedHashMap.merge retains the order of the first external block.
    externalDataSeriesDataSizes: Vec<(DataSeries, i64)>,
    externalTagDataSizes: Vec<(i32, i64)>,
    coreBlocksDataSize: i64,
    recordCount: i64,
}

pub(super) fn doAnalysis(input: &HtsPath, out: &mut impl Write, countLimit: i64) -> HtsResult<()> {
    let path = input.toPath().map_err(|e| exception(IO, e))?;
    let file = File::open(path).map_err(|e| file_error(IO, &path.to_string_lossy(), e))?;
    let mut stream = CountingInputStream::new(InputStreamUtils::fromReader(BufReader::new(file)));
    let mut analyzer = CRAMAnalyzer::default();
    let header = analyzeCRAMHeader(&mut stream, input.getRawInputString(), out)
        .map_err(|e| exception(RUNTIME, e))?;
    let version = header.getCRAMVersion();
    let mut count = 0_i32;
    while i64::from(count) < countLimit {
        let offset = stream.getCount();
        let container = Container::fromInputStream(&version, &mut stream, offset)
            .map_err(|e| exception(IO, e))?;
        count = count.wrapping_add(1);
        if analyzer.analyzeContainer(&container, count, out).map_err(|e| exception(RUNTIME, e))? {
            break;
        }
    }
    writeln!(out, "\nTotal Record Count: {}", analyzer.recordCount).map_err(|e| exception(RUNTIME, e))?;
    analyzer.emitDataDistribution(out).map_err(|e| exception(RUNTIME, e))
}

fn analyzeCRAMHeader(input: &mut impl CramInput, name: &str, out: &mut impl Write) -> io::Result<CramHeader> {
    let header = CramIO::readCramHeader(input)?;
    let version = header.getCRAMVersion();
    writeln!(out, "\nCRAM File: {name}")?;
    writeln!(out, "CRAM Version: {}", version.toString())?;
    writeln!(out, "CRAM ID Contents: {}", encode_id(header.getId()))?;
    let sam = Container::readSAMFileHeaderContainer(&version, input, Some(name))?;
    writeln!(out, "\n{}", sam.toString())?;
    let dictionary = sam.getSequenceDictionary();
    writeln!(out, "{}", dictionary.toString().map_err(io::Error::other)?)?;
    for sequence in dictionary.getSequences() {
        writeln!(out, "{sequence}")?;
    }
    Ok(header)
}

impl CRAMAnalyzer {
    fn analyzeContainer(&mut self, container: &Container, count: i32, out: &mut impl Write) -> io::Result<bool> {
        writeln!(out, "\n***Container #:{count} {} byteOffset={}",
            container.getContainerHeader().toString(), container.getContainerByteOffset())?;
        if container.isEOF() { return Ok(true); }
        let header = container.getCompressionHeader()
            .ok_or_else(|| io::Error::other("Missing CRAM compression header"))?;
        let byId = analyzeCompressionHeader(&header, out)?;
        for (i, slice) in container.getSlices().iter().enumerate() {
            self.analyzeSlice(slice, i + 1, &byId, out)?;
        }
        Ok(false)
    }

    fn analyzeSlice(&mut self, slice: &Slice, count: usize, byId: &SeriesById, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "\n******Slice #: {count} {}", slice.toString())?;
        let header = slice.getSliceHeaderBlock().map_or_else(|| "null".into(), |b| b.toString());
        writeln!(out, "{:<50} {header}", "Header block ")?;
        let blocks = slice.getSliceBlocks();
        let core = blocks.getCoreBlock();
        writeln!(out, "{:<50} {}", "Core block ", core.toString())?;
        let reference = slice.getEmbeddedReferenceContentID();
        if reference != Slice::EMBEDDED_REFERENCE_ABSENT_CONTENT_ID {
            writeln!(out, "Embedded reference block ID {reference}")?;
        }
        self.coreBlocksDataSize = self.coreBlocksDataSize.wrapping_add(i64::from(core.getCompressedContentSize()));
        for id in blocks.getExternalContentIDs() {
            let series = byId.get(&id).copied();
            let name = series.map_or_else(|| id.to_string(), |s| s.getCanonicalName().to_owned());
            let block = blocks.getExternalBlock(id).ok_or_else(|| io::Error::other("Missing external block"))?;
            writeln!(out, "{:<50} {}", format!("External Block ({name}):"), block.toString())?;
            self.updateDataDistribution(series, id, block.getCompressedContentSize());
        }
        self.recordCount = self.recordCount.wrapping_add(i64::from(slice.getNumberOfRecords()));
        Ok(())
    }

    fn updateDataDistribution(&mut self, series: Option<DataSeries>, id: i32, size: i32) {
        fn merge<K: Eq>(values: &mut Vec<(K, i64)>, key: K, size: i32) {
            if let Some((_, total)) = values.iter_mut().find(|(k, _)| *k == key) {
                *total = total.wrapping_add(i64::from(size));
            } else {
                values.push((key, i64::from(size)));
            }
        }
        match series {
            Some(s) => merge(&mut self.externalDataSeriesDataSizes, s, size),
            None => merge(&mut self.externalTagDataSizes, id, size),
        }
    }

    fn emitDataDistribution(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "\nCore Block(s) Total: {}\n", grouped(self.coreBlocksDataSize))?;
        writeln!(out, "External Data Series Totals (external block resolution - all core data encodings accrue to the core block):\n")?;
        for (series, size) in &self.externalDataSeriesDataSizes {
            writeln!(out, "{}: {}", series.name(), grouped(*size))?;
        }
        writeln!(out, "\nTag Series Distribution:\n")?;
        for &(id, size) in &self.externalTagDataSizes {
            writeln!(out, "{id} ({}): {}", decomposeTagNameAndType(id), grouped(size))?;
        }
        Ok(())
    }
}

fn analyzeCompressionHeader(header: &CompressionHeader, out: &mut impl Write) -> io::Result<SeriesById> {
    analyzePreservationMap(header, out)?;
    let ids = analyzeDataSeriesEncodingMap(header, out)?;
    analyzeTagEncodingMap(header, out)?;
    Ok(ids)
}

fn analyzePreservationMap(header: &CompressionHeader, out: &mut impl Write) -> io::Result<()> {
    writeln!(out, "Requires reference ({}); Preserved read names ({}); APDelta ({})",
        header.isReferenceRequired(), header.isPreserveReadNames(), header.isAPDelta())
}

fn analyzeDataSeriesEncodingMap(header: &CompressionHeader, out: &mut impl Write) -> io::Result<SeriesById> {
    let mut ids = SeriesById::new();
    writeln!(out, "\nData Series Encodings:\n")?;
    let encodings = header.getEncodingMap();
    for &series in DataSeries::values() {
        let name = format!("DataSeries ({}/{})", series.getCanonicalName(), series.name());
        if let Some(descriptor) = encodings.getEncodingDescriptorForDataSeries(series) {
            let encoding = EncodingFactory::createCRAMEncoding(series.getType(), &descriptor)?;
            if let Some(id) = contentIDFromExternalDescriptor(&descriptor, &encoding)? {
                ids.insert(id, series);
            }
            writeln!(out, "{name:<50} {}", encodingDescriptorAsString(&descriptor, &encoding))?;
        } else {
            writeln!(out, "{name:<50} not present")?;
        }
    }
    Ok(ids)
}

fn analyzeTagEncodingMap(header: &CompressionHeader, out: &mut impl Write) -> io::Result<()> {
    writeln!(out, "\nTag Encodings:")?;
    for (&id, descriptor) in header.getTagEncodingMap() {
        let name = format!("Content ID/Tag ({id}/{})", decomposeTagNameAndType(id));
        let encoding = EncodingFactory::createCRAMEncoding(DataSeriesType::BYTE_ARRAY, descriptor)?;
        writeln!(out, "{name:<50} {}", encodingDescriptorAsString(descriptor, &encoding))?;
    }
    Ok(())
}

fn encodingDescriptorAsString(descriptor: &EncodingDescriptor, encoding: &FactoryEncoding) -> String {
    format!("{} ({})", descriptor.getEncodingID().name(), encoding.toString())
}

fn contentIDFromExternalDescriptor(descriptor: &EncodingDescriptor, encoding: &FactoryEncoding) -> io::Result<Option<i32>> {
    let skip = match descriptor.getEncodingID() {
        EncodingID::EXTERNAL => 0,
        EncodingID::BYTE_ARRAY_STOP => 1,
        _ => return Ok(None),
    };
    let bytes = encoding.toSerializedEncodingParams()?;
    let params = bytes.get(skip..).ok_or_else(|| io::Error::other("Missing byte array stop code"))?;
    ITF8::readUnsignedITF8Bytes(params).map(Some)
}

fn decomposeTagNameAndType(id: i32) -> String { ReadTag::intToNameType4Bytes(id) }

// String.format("%,d") for the US locale of the GATK command line.
fn grouped(value: i64) -> String {
    let digits = value.unsigned_abs().to_string();
    let mut text = String::with_capacity(digits.len() + digits.len() / 3 + 1);
    if value < 0 { text.push('-'); }
    for (i, digit) in digits.bytes().enumerate() {
        if i != 0 && (digits.len() - i) % 3 == 0 { text.push(','); }
        text.push(digit as char);
    }
    text
}
