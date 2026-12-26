//! FeatureIntervalIterator.java. Queries use the on-disk feature index.
//! Only records overlapping the immediately preceding query are duplicates.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    tribble::{
        index::{Index, IndexFactory},
        readers::TabixReader,
    },
};
use std::{
    fs::File,
    io::{BufRead, BufReader, Seek, SeekFrom},
    path::Path,
};

pub fn featureIsNovel(
    previous: Option<&SimpleInterval>,
    contig: &str,
    start: i32,
    end: i32,
) -> bool {
    previous.is_none_or(|q| q.getContig() != contig || q.getEnd() < start || end < q.getStart())
}

pub fn queryText<T>(
    path: &Path,
    intervals: &[SimpleInterval],
    decode: fn(&str) -> HtsResult<Option<T>>,
    location: fn(&T) -> (&str, i32, i32),
    mut apply: impl FnMut(T) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut previous = None;
    if IOUtil::hasBlockCompressedExtensionPath(path) {
        let mut reader = TabixReader::new(&path.to_string_lossy()).map_err(user)?;
        for q in intervals {
            for row in reader.queryChromosome(q.getContig(), q.getStart() - 1, q.getEnd()) {
                if let Some(feature) = decode(&row.map_err(user)?)? {
                    let (name, start, end) = location(&feature);
                    if featureIsNovel(previous, name, start, end) {
                        apply(feature)?;
                    }
                }
            }
            previous = Some(q);
        }
        reader.close();
        return Ok(());
    }
    let index = IndexFactory::loadIndex(&format!("{}.idx", path.display())).map_err(user)?;
    let mut stream = BufReader::new(File::open(path).map_err(user)?);
    let mut line = String::new();
    for q in intervals {
        let blocks = index
            .getBlocks(q.getContig(), q.getStart() - 1, q.getEnd())
            .map_err(user)?;
        for block in blocks {
            let mut pos = block.getStartPosition();
            stream
                .seek(SeekFrom::Start(u64::try_from(pos).map_err(user)?))
                .map_err(user)?;
            while pos < block.getEndPosition() {
                line.clear();
                let n = stream.read_line(&mut line).map_err(user)?;
                if n == 0 {
                    break;
                }
                pos += n as i64;
                let Some(feature) = decode(line.trim_end_matches(['\r', '\n']))? else {
                    continue;
                };
                let (name, start, end) = location(&feature);
                if name != q.getContig() || start > q.getEnd() {
                    break;
                }
                if end >= q.getStart() && featureIsNovel(previous, name, start, end) {
                    apply(feature)?;
                }
            }
        }
        previous = Some(q);
    }
    Ok(())
}
