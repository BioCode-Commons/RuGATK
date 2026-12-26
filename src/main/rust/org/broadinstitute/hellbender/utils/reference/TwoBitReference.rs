//! GATK two-bit reference. Metadata is indexed once in file order, while
//! sequence bytes stay packed until a reference window is requested.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{reference::ReferenceSequence, SAMSequenceDictionary, SAMSequenceRecord},
};
use std::{
    collections::HashMap,
    fs::{self, File},
    io::{BufRead, BufReader, Cursor, ErrorKind, Seek, SeekFrom},
};

pub const TWO_BIT_SIGNATURE: i32 = 0x1A412743;
pub const TWO_BIT_SUPPORTED_VERSION: i32 = 0;
pub const TWO_BIT_EXTENSION: &str = ".2bit";
pub const HEADER_LENGTH_IN_BYTES: usize = 16;

fn malformed(path: &str, message: impl std::fmt::Display) -> Failure {
    user(format!("File {path} is malformed: {message}"))
}

fn unreadable(path: &str, message: impl std::fmt::Display) -> Failure {
    user(format!("Couldn't read file {path}. Error was: {message}"))
}

fn underflow() -> Failure {
    Failure(3, "java.nio.BufferUnderflowException".into())
}

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn count(value: i32) -> HtsResult<usize> {
    value.try_into().map_err(|_| Failure(3, format!("java.lang.NegativeArraySizeException: {value}")))
}

struct Buffer<'a, R> {
    raw: R,
    path: &'a str,
    length: usize,
    position: usize,
    littleEndian: bool,
}

impl<'a, R: BufRead + Seek> Buffer<'a, R> {
    fn new(raw: R, path: &'a str, length: usize) -> Self {
        Self { raw, path, length, position: 0, littleEndian: true }
    }

    fn read(&mut self, bytes: &mut [u8]) -> HtsResult<()> {
        self.raw.read_exact(bytes).map_err(|error| {
            if error.kind() == ErrorKind::UnexpectedEof {
                underflow()
            } else {
                unreadable(self.path, "Unable to load bytes from 2bit input file")
            }
        })?;
        self.position += bytes.len();
        Ok(())
    }

    // Consume forward gaps through the same reader, including packed DNA.
    // This keeps I/O failures observable on a dictionary-only traversal.
    // A read-only in-memory Cursor skips those spans without copying them.
    fn moveTo(&mut self, offset: usize) -> HtsResult<()> {
        if offset < self.position {
            self.raw.seek(SeekFrom::Start(offset as u64)).map_err(|_| {
                unreadable(self.path, "Unable to load bytes from 2bit input file")
            })?;
            self.position = offset;
        }
        while self.position < offset {
            let available = self.raw.fill_buf().map_err(|_| {
                unreadable(self.path, "Unable to load bytes from 2bit input file")
            })?;
            if available.is_empty() {
                return Err(underflow());
            }
            let n = available.len().min(offset - self.position);
            self.raw.consume(n);
            self.position += n;
        }
        Ok(())
    }

    fn getInt(&mut self) -> HtsResult<i32> {
        let mut bytes = [0; 4];
        self.read(&mut bytes)?;
        Ok(if self.littleEndian { i32::from_le_bytes(bytes) } else { i32::from_be_bytes(bytes) })
    }

    fn readHeader(&mut self, referencePath: &str) -> HtsResult<i32> {
        let signature = self.getInt()?;
        if signature != TWO_BIT_SIGNATURE {
            if signature.swap_bytes() != TWO_BIT_SIGNATURE {
                return Err(malformed(referencePath, format!(
                    "File does not start with the required 2bit signature value {TWO_BIT_SIGNATURE}"
                )));
            }
            self.littleEndian = false;
        }
        let version = self.getInt()?;
        if version != TWO_BIT_SUPPORTED_VERSION {
            return Err(unreadable(referencePath, format!(
                "File is version {version}, but we only support version {TWO_BIT_SUPPORTED_VERSION}"
            )));
        }
        let sequenceCount = self.getInt()?;
        if sequenceCount < 0 {
            return Err(malformed(referencePath, format!(
                "Negative sequence count in 2bit header: {sequenceCount}"
            )));
        }
        let reservedValue = self.getInt()?;
        if reservedValue != 0 {
            return Err(malformed(referencePath, format!(
                "Reserved header value must be 0 according to the 2bit spec, but found {reservedValue}"
            )));
        }
        debug_assert_eq!(self.position, HEADER_LENGTH_IN_BYTES);
        Ok(sequenceCount)
    }

    // The position and size arrays occupy adjacent spans. Validate both
    // before reserving storage, then fill the blocks in two passes.
    fn convertTwoBitBlocksToSortedMergedIntervals(&mut self, contig: &str) -> HtsResult<Vec<Block>> {
        let n = count(self.getInt()?)?;
        if n > self.length.saturating_sub(self.position) / 8 {
            return Err(underflow());
        }
        let mut blocks = Vec::with_capacity(n);
        for _ in 0..n {
            blocks.push(Block { start: self.getInt()?.wrapping_add(1), end: 0 });
        }
        for block in &mut blocks {
            let start = block.start;
            let end = start.wrapping_add(self.getInt()?).wrapping_sub(1);
            if start < 1 || end < start {
                SimpleInterval::new(Some(contig), start, end)
                    .map_err(|e| Failure(3, e.to_string()))?;
            }
            block.end = end;
        }
        blocks.sort_unstable_by_key(|b| b.start);
        // IntervalMergingRule.ALL joins touching as well as overlapping blocks.
        blocks.dedup_by(|current, previous| {
            if current.start > previous.end.saturating_add(1) {
                return false;
            }
            previous.end = previous.end.max(current.end);
            true
        });
        Ok(blocks)
    }
}

struct Block {
    start: i32,
    end: i32,
}

struct TwoBitSequenceRecord {
    sequenceIndex: i32,
    sequenceBasesStartOffset: usize,
    dnaSize: i32,
    nBlocks: Vec<Block>,
    maskedBlocks: Vec<Block>,
}

pub struct TwoBitReference {
    referencePath: String,
    preserveCase: bool,
    rawBytes: Vec<u8>,
    sequenceRecords: HashMap<String, TwoBitSequenceRecord>,
    sequenceDictionary: SAMSequenceDictionary,
}

impl TwoBitReference {
    pub fn new(spec: &HtsPath) -> HtsResult<Self> {
        Self::withPreserveCase(spec, false)
    }

    fn checkedFile(spec: &HtsPath) -> HtsResult<(&std::path::Path, usize)> {
        if !spec.getURIPath().is_some_and(|s| s.ends_with(TWO_BIT_EXTENSION)) {
            return Err(invalid("Twobit reference must end with a .2bit extension"));
        }
        let referencePath = spec.getRawInputString();
        let file = spec.toPath().map_err(user)?;
        let size = fs::metadata(file).map_err(|_| unreadable(
            referencePath, "Error while checking the size of the 2bit reference file"
        ))?.len();
        if size > i32::MAX as u64 {
            return Err(unreadable(referencePath, format!(
                "We currently only support 2bit references up to {} bytes in size, but this file is {size} bytes. This limitation may be removed in a future release.",
                i32::MAX
            )));
        }
        Ok((file, size as usize))
    }

    // Spark count reductions request the dictionary and then drop the
    // reference immediately. Parse the same header, index and masks, but
    // recycle a bounded input buffer instead of keeping the entire genome.
    pub(crate) fn dictionaryOnly(spec: &HtsPath) -> HtsResult<SAMSequenceDictionary> {
        let (path, length) = Self::checkedFile(spec)?;
        let name = spec.getRawInputString();
        let file = File::open(path)
            .map_err(|_| unreadable(name, "Unable to load bytes from 2bit input file"))?;
        let mut bytes = Buffer::new(BufReader::with_capacity(1 << 20, file), name, length);
        let count = bytes.readHeader(name)?;
        let (_, dictionary) =
            Self::readSequenceRecordIndexAndMetadata(name, &mut bytes, count, false)?;
        bytes.moveTo(length)?;
        Ok(dictionary)
    }

    pub fn withPreserveCase(spec: &HtsPath, preserveCase: bool) -> HtsResult<Self> {
        let referencePath = spec.getRawInputString();
        let (file, _) = Self::checkedFile(spec)?;
        let rawBytes = fs::read(file)
            .map_err(|_| unreadable(referencePath, "Unable to load bytes from 2bit input file"))?;
        let mut bytes = Buffer::new(Cursor::new(rawBytes.as_slice()), referencePath, rawBytes.len());
        let sequenceCount = bytes.readHeader(referencePath)?;
        let (sequenceRecords, sequenceDictionary) =
            Self::readSequenceRecordIndexAndMetadata(referencePath, &mut bytes, sequenceCount, true)?;
        Ok(Self {
            referencePath: referencePath.to_owned(),
            preserveCase,
            rawBytes,
            sequenceRecords,
            sequenceDictionary,
        })
    }

    fn readSequenceRecordIndexAndMetadata<R: BufRead + Seek>(
        path: &str,
        bytes: &mut Buffer<'_, R>,
        sequenceCount: i32,
        keepRecords: bool,
    ) -> HtsResult<(HashMap<String, TwoBitSequenceRecord>, SAMSequenceDictionary)> {
        let mut names = Vec::new();
        let mut index = HashMap::new();
        for i in 0..sequenceCount {
            let mut length = [0];
            bytes.read(&mut length)?;
            let mut nameBytes = [0; i8::MAX as usize];
            let nameBytes = &mut nameBytes[..count(i32::from(length[0] as i8))?];
            bytes.read(nameBytes)?;
            let name = String::from_utf8_lossy(nameBytes).into_owned();
            let offset = bytes.getInt()?;
            // Java LinkedHashMap retains the first insertion position but
            // replaces the value on a duplicate key.
            if index.insert(name.clone(), (i, offset)).is_none() {
                names.push(name);
            }
        }
        let mut sequenceRecords = HashMap::with_capacity(if keepRecords { names.len() } else { 0 });
        let mut dictionary = SAMSequenceDictionary::new();
        for name in names {
            let (sequenceIndex, offset) = index[&name];
            if offset < 0 {
                return Err(invalid(format!("newPosition < 0: ({offset} < 0)")));
            }
            if offset as usize > bytes.length {
                return Err(invalid(format!("newPosition > limit: ({offset} > {})", bytes.length)));
            }
            bytes.moveTo(offset as usize)?;
            let dnaSize = bytes.getInt()?;
            let nBlocks = bytes.convertTwoBitBlocksToSortedMergedIntervals(&name)?;
            let maskedBlocks = bytes.convertTwoBitBlocksToSortedMergedIntervals(&name)?;
            if bytes.getInt()? != 0 {
                return Err(malformed(path, format!(
                    "Reserved value for sequence {name} must be zero, but is non-zero"
                )));
            }
            let record = SAMSequenceRecord::new(&name, dnaSize).map_err(invalid)?;
            dictionary.addSequence(record).map_err(invalid)?;
            if !keepRecords {
                continue;
            }
            sequenceRecords.insert(name, TwoBitSequenceRecord {
                sequenceIndex,
                sequenceBasesStartOffset: bytes.position,
                dnaSize,
                nBlocks,
                maskedBlocks,
            });
        }
        Ok((sequenceRecords, dictionary))
    }

    pub fn getSequenceDictionary(&self) -> &SAMSequenceDictionary {
        &self.sequenceDictionary
    }

    pub fn getReferenceBases(&self, interval: &SimpleInterval) -> HtsResult<ReferenceSequence> {
        let name = interval.getContig();
        let record = self.sequenceRecords.get(name).ok_or_else(|| invalid(format!(
            "Sequence {name} not present in 2bit file {}", self.referencePath
        )))?;
        if interval.getEnd() > record.dnaSize {
            return Err(invalid(format!(
                "Query interval {interval} ends after the end of sequence {name} (length {})",
                record.dnaSize
            )));
        }
        let first = (interval.getStart() - 1) as usize;
        let end = interval.getEnd() as usize;
        let offset = record.sequenceBasesStartOffset;
        let packed = self.rawBytes.get(offset..).ok_or_else(underflow)?;
        if end.div_ceil(4) > packed.len() {
            return Err(underflow());
        }
        let mut bases = Vec::with_capacity(end - first);
        // The first symbol occupies bits 7..6. Byte order only affects
        // integer metadata, never the sequence data.
        for i in first..end {
            let code = (packed[i / 4] >> (6 - (i % 4) * 2)) & 3;
            bases.push(b"TCAG"[usize::from(code)]);
        }
        // Apply N blocks last: an N takes precedence over a lower-case mask.
        if self.preserveCase {
            Self::applyBlocks(&record.maskedBlocks, interval, &mut bases, |x| x.make_ascii_lowercase());
        }
        Self::applyBlocks(&record.nBlocks, interval, &mut bases, |x| x.fill(b'N'));
        Ok(ReferenceSequence::new(name, record.sequenceIndex, bases))
    }

    fn applyBlocks(
        blocks: &[Block],
        interval: &SimpleInterval,
        bases: &mut [u8],
        apply: impl Fn(&mut [u8]),
    ) {
        let start = interval.getStart();
        // Merged blocks are disjoint. Find the first possible overlap,
        // instead of rescanning the entire chromosome for each query.
        let first = blocks.partition_point(|b| b.end < start);
        for block in &blocks[first..] {
            if block.start > interval.getEnd() {
                break;
            }
            let a = (block.start.max(start) - start) as usize;
            let b = (block.end.min(interval.getEnd()) - start) as usize;
            apply(&mut bases[a..=b]);
        }
    }

    pub fn close(&self) {}
}
