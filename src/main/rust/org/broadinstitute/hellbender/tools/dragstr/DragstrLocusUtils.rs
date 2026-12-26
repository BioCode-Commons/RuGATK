//! Big-endian GATK STR site records and sparse byte offsets.
#![allow(non_snake_case)]
use crate::dragstr_locus::DragstrLocus;
use crate::failure::HtsResult;
use std::{
    collections::BTreeMap,
    io::{BufReader, Read, Seek, SeekFrom},
};

pub(crate) struct BinaryTableIndex(BTreeMap<i32, Vec<(i32, u64)>>);
impl BinaryTableIndex {
    pub(crate) fn load(source: &Path) -> io::Result<Self> {
        let mut stream = BufReader::new(File::open(source)?);
        let mut result = BTreeMap::<i32, Vec<(i32, u64)>>::new();
        let mut buf = [0u8; 16];
        while stream.read(&mut buf[..1])? != 0 {
            stream.read_exact(&mut buf[1..])?;
            let chr = i32::from_be_bytes(buf[..4].try_into().unwrap());
            let start = i32::from_be_bytes(buf[4..8].try_into().unwrap());
            let offset = u64::from_be_bytes(buf[8..].try_into().unwrap());
            result.entry(chr).or_default().push((start, offset));
        }
        Ok(Self(result))
    }
    fn offset(&self, idx: i32, start: i32, end: i32) -> Option<u64> {
        let entries = self.0.get(&idx)?;
        if entries.first()?.0 > end {
            return None;
        }
        let (mut i, mut j) = (0, entries.len() - 1);
        // Keep upstream's exact-match behavior for repeated site starts.
        while i < j {
            let k = i + (j - i) / 2;
            match entries[k].0.cmp(&start) {
                std::cmp::Ordering::Less => i = (k + 1).min(j),
                std::cmp::Ordering::Greater => j = k.saturating_sub(1).max(i),
                std::cmp::Ordering::Equal => return Some(entries[k].1),
            }
        }
        while i > 0 && entries[i].0 > start {
            i -= 1;
        }
        Some(entries[i].1)
    }
}
pub(crate) struct SitesReader {
    stream: Option<BufReader<File>>,
    idx: i32,
    start: i64,
    end: i64,
}
impl SitesReader {
    pub(crate) fn binaryReader(
        path: &Path,
        index: &BinaryTableIndex,
        idx: i32,
        start: i32,
        end: i32,
    ) -> io::Result<Self> {
        let stream = if let Some(offset) = index.offset(idx, start, end) {
            let mut file = File::open(path)?;
            file.seek(SeekFrom::Start(offset))?;
            Some(BufReader::new(file))
        } else {
            None
        };
        Ok(Self {
            stream,
            idx,
            start: start.into(),
            end: end.into(),
        })
    }
    pub(crate) fn readRecord(&mut self) -> HtsResult<Option<DragstrLocus>> {
        let Some(input) = &mut self.stream else {
            return Ok(None);
        };
        let mut row = [0; 23];
        while input
            .read(&mut row[..1])
            .map_err(crate::variant_walker::native::user)?
            != 0
        {
            input
                .read_exact(&mut row[1..])
                .map_err(crate::variant_walker::native::user)?;
            let c = i32::from_be_bytes(row[..4].try_into().unwrap());
            let start = i64::from_be_bytes(row[4..12].try_into().unwrap());
            if c != self.idx || start > self.end {
                break;
            }
            if start >= self.start {
                let length = i16::from_be_bytes(row[13..15].try_into().unwrap());
                let mask = i64::from_be_bytes(row[15..].try_into().unwrap());
                return DragstrLocus::make(c, start, row[12], length, mask).map(Some);
            }
        }
        self.stream = None;
        Ok(None)
    }
}
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};
const INDEX_BYTE_INTERVAL: u64 = 1 << 16;
pub(crate) struct SitesWriter {
    data: BufWriter<File>,
    index: BufWriter<File>,
    text: Option<BufWriter<File>>,
    lastChromosomeIndex: i32,
    offset: u64,
    lastEntryOffset: u64,
    headerWritten: bool,
}
impl SitesWriter {
    pub(crate) fn binaryWriter(dir: &Path, text: bool) -> io::Result<Self> {
        let data = BufWriter::new(File::create(dir.join("sites.bin"))?);
        let index = BufWriter::new(File::create(dir.join("sites.idx"))?);
        let text = if text {
            Some(BufWriter::new(File::create(dir.join("sites.txt"))?))
        } else {
            None
        };
        Ok(Self {
            data,
            index,
            text,
            lastChromosomeIndex: -1,
            offset: 0,
            lastEntryOffset: 0,
            headerWritten: false,
        })
    }
    fn outputIndexWhenApplies(&mut self, record: &DragstrLocus) -> io::Result<()> {
        if record.chromosomeIndex != self.lastChromosomeIndex
            || self.offset - self.lastEntryOffset >= INDEX_BYTE_INTERVAL
        {
            self.index
                .write_all(&record.chromosomeIndex.to_be_bytes())?;
            self.index.write_all(&(record.start as i32).to_be_bytes())?;
            self.index.write_all(&self.offset.to_be_bytes())?;
            self.lastEntryOffset = self.offset;
            self.lastChromosomeIndex = record.chromosomeIndex;
        }
        Ok(())
    }
    fn textHeader(&mut self) -> io::Result<()> {
        if !self.headerWritten {
            if let Some(out) = &mut self.text {
                writeln!(
                    out,
                    "chridx\tchrid\tstart\tend\tperiod\tmask\tmask_bin\tlength_bp\tlength_rp"
                )?;
            }
            self.headerWritten = true;
        }
        Ok(())
    }
    pub(crate) fn writeRecord(&mut self, r: &DragstrLocus, id: &str) -> io::Result<()> {
        self.outputIndexWhenApplies(r)?;
        self.data.write_all(&r.chromosomeIndex.to_be_bytes())?;
        self.data.write_all(&r.start.to_be_bytes())?;
        self.data.write_all(&[r.period])?;
        self.data.write_all(&r.length.to_be_bytes())?;
        self.data.write_all(&r.mask.to_be_bytes())?;
        self.offset += 23;
        self.textHeader()?;
        if let Some(out) = &mut self.text {
            writeln!(
                out,
                "{}\t{id}\t{}\t{}\t{}\t{}\t{:b}\t{}\t{}",
                r.chromosomeIndex,
                r.start,
                r.getEnd(),
                r.period,
                r.mask,
                r.mask,
                r.length,
                r.getRepeats()
            )?;
        }
        Ok(())
    }
    pub(crate) fn flush(&mut self) -> io::Result<()> {
        self.data.flush()?;
        self.index.flush()?;
        self.textHeader()?;
        if let Some(out) = &mut self.text {
            out.flush()?;
        }
        Ok(())
    }
}
