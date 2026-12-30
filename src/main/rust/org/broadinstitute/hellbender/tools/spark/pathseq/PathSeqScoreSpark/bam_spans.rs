//! Physical BAM spans for first-query-group discovery and later read actions.
//!
//! The boundary checks follow Disq 0.3.8 BamSource, BamRecordGuesser and
//! BgzfBlockGuesser. They inspect framing and up to ten candidate records;
//! they do not run SAM validation on the remainder of a partition.
//!
//! Derived from Disq, Copyright (c) 2018-2019 Disq contributors, MIT License.
//! Permission is hereby granted, free of charge, to any person obtaining a copy
//! of this software and associated documentation files (the "Software"), to deal
//! in the Software without restriction, including without limitation the rights
//! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//! copies of the Software, and to permit persons to whom the Software is
//! furnished to do so, subject to the following conditions:
//! The above copyright notice and this permission notice shall be included in
//! all copies or substantial portions of the Software.
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
//! THE SOFTWARE.
use crate::{failure::HtsResult, user_exception::UserException};
use ruhtsjdk::htsjdk::samtools::{
    util::BlockCompressedInputStream, BAMFileSpan, Chunk, SAMFileHeader, SBIIndex,
};
use std::{fs::File, io::{self, Read, Seek, SeekFrom}, path::Path};

pub(super) fn discover(path: &Path, sbi: Option<&Path>, header: &SAMFileHeader,
    split: u64, count: usize) -> HtsResult<Vec<Option<BAMFileSpan>>> {
    let length = path.metadata().map_err(user)?.len();
    let index = sbi.map(SBIIndex::load).transpose().map_err(user)?;
    let mut compressed = File::open(path).map_err(user)?;
    let mut decoded = BlockCompressedInputStream::fromFile(path).map_err(user)?;
    let mut result = Vec::with_capacity(count);
    for id in 0..count {
        let start = id as u64 * split;
        let end = if id + 1 == count { length } else { start + split };
        let chunk = if let Some(index) = &index {
            index.getChunk(start as i64, end as i64).map_err(user)?
        } else {
            first_record(&mut compressed, &mut decoded, header, start, end)
                .map(|first| Chunk::new(first, (end << 16) as i64))
        };
        result.push(chunk.map(BAMFileSpan::fromChunk));
    }
    decoded.close().map_err(user)?;
    Ok(result)
}
fn user(e: impl std::fmt::Display) -> crate::failure::Failure { UserException::new(e.to_string()) }

fn first_record(compressed: &mut File, decoded: &mut BlockCompressedInputStream<'_>,
    header: &SAMFileHeader, mut position: u64, end: u64) -> Option<i64> {
    let mut searched = 0usize;
    while position < end {
        let block = next_block(compressed, position, end)?;
        position = block.position + block.compressed as u64;
        for offset in 0..block.uncompressed.max(0) {
            searched += 1;
            if searched > 10_000_000 { return None; }
            let candidate = ((block.position << 16) | offset as u64) as i64;
            if check_record_start(decoded, header, candidate) { return Some(candidate); }
        }
    }
    None
}
struct Block { position: u64, compressed: i64, uncompressed: i32 }
fn read_at<const N: usize>(input: &mut File, position: u64) -> io::Result<[u8; N]> {
    input.seek(SeekFrom::Start(position))?;
    let mut bytes = [0u8; N]; input.read_exact(&mut bytes)?; Ok(bytes)
}
fn next_block(input: &mut File, position: u64, end: u64) -> Option<Block> {
    next_block_inner(input, position, end).ok().flatten()
}
fn next_block_inner(input: &mut File, mut p: u64, end: u64) -> io::Result<Option<Block>> {
    const MAGIC: u32 = 0x04088b1f;
    loop {
        loop {
            let n = u32::from_le_bytes(read_at(input, p)?);
            if n == MAGIC { break; }
            p += if n >> 8 == MAGIC & 0x00ffffff { 1 }
                else if n >> 16 == MAGIC & 0x0000ffff { 2 } else { 3 };
            if p >= end { return Ok(None); }
        }
        let p0 = p;
        p += 10;
        let xlen = u16::from_le_bytes(read_at(input, p)?) as u64;
        p += 2;
        let sub_end = p + xlen;
        while p < sub_end {
            let sub = read_at::<4>(input, p)?;
            if u32::from_le_bytes(sub) != 0x00024342 {
                p += 4 + u16::from_le_bytes([sub[2], sub[3]]) as u64;
                continue;
            }
            let bsize = u16::from_le_bytes(read_at(input, p + 4)?) as i64;
            p += 6;
            while p < sub_end {
                let sub = read_at::<4>(input, p)?;
                p += 4 + u16::from_le_bytes([sub[2], sub[3]]) as u64;
            }
            if p != sub_end { break; }
            let size_position = p as i64 + bsize - xlen as i64 - 19 + 4;
            if size_position < 0 { return Ok(None); }
            p = size_position as u64;
            let uncompressed = i32::from_le_bytes(read_at(input, p)?);
            let compressed = p as i64 + 4 - p0 as i64;
            if compressed <= 0 { return Ok(None); }
            return Ok(Some(Block { position:p0, compressed, uncompressed }));
        }
        p = p0 + 4;
    }
}
fn check_record_start(input: &mut BlockCompressedInputStream<'_>, header: &SAMFileHeader,
    mut pointer: i64) -> bool {
    for checked in 0..10 {
        match check_record(input, header, pointer) {
            Ok(Some(next)) => pointer = next,
            Ok(None) => return false,
            Err(error) => return error.kind() == io::ErrorKind::UnexpectedEof && checked > 0,
        }
    }
    true
}
fn seek(input: &mut BlockCompressedInputStream<'_>, pointer: i64) -> io::Result<()> {
    input.seek(pointer).map_err(|e| {
        if e.to_string().starts_with("Invalid file pointer") {
            io::Error::new(io::ErrorKind::UnexpectedEof, e)
        } else { e }
    })
}
fn check_record(input: &mut BlockCompressedInputStream<'_>, header: &SAMFileHeader,
    pointer: i64) -> io::Result<Option<i64>> {
    seek(input, pointer)?;
    let mut fixed = [0u8; 36]; input.read_exact(&mut fixed)?;
    let int = |at: usize| i32::from_le_bytes(fixed[at..at+4].try_into().unwrap());
    let remaining = int(0);
    let dict = header.getSequenceDictionary();
    for (id, position) in [(int(4),int(8)),(int(24),int(28))] {
        if id < -1 || id >= dict.size() as i32 || position < -1 { return Ok(None); }
        if id >= 0 && position > dict.getSequences()[id as usize].getSequenceLength() { return Ok(None); }
    }
    let name_length = (int(12) & 0xff) as usize;
    if name_length < 2 { return Ok(None); }
    let flags = (int(16) as u32) >> 16;
    let cigar_ops = int(16) & 0xffff;
    let sequence_length = int(20).wrapping_add(int(20).wrapping_add(1) / 2);
    let primary = flags & (0x100 | 0x800) == 0;
    if flags & 4 == 0 && ((sequence_length == 0 && primary) || cigar_ops == 0) { return Ok(None); }
    let mut name = [0u8;255]; input.read_exact(&mut name[..name_length])?;
    if name[name_length-1] != 0 || name[..name_length-1].iter().any(|b| !matches!(*b,b'!'..=b'?'|b'A'..=b'~')) { return Ok(None); }
    for _ in 0..cigar_ops {
        let mut op = [0u8;4]; input.read_exact(&mut op)?;
        let op = i32::from_le_bytes(op);
        if op == -1 { return Err(io::ErrorKind::UnexpectedEof.into()); }
        if op & 15 > 8 { return Ok(None); }
    }
    let minimum = 32i32.wrapping_add(name_length as i32).wrapping_add(cigar_ops * 4).wrapping_add(sequence_length);
    if remaining < minimum { return Ok(None); }
    seek(input,pointer)?;
    let skip = remaining.wrapping_add(4) as i64;
    if skip > 0 {
        let copied = io::copy(&mut Read::take(&mut *input,skip as u64), &mut io::sink())?;
        if copied != skip as u64 { return Err(io::ErrorKind::UnexpectedEof.into()); }
    }
    Ok(Some(input.getFilePointer()))
}
