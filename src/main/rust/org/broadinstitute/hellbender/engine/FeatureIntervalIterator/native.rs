//! FeatureIntervalIterator.java. Queries use the on-disk feature index.
//! Only records overlapping the immediately preceding query are duplicates.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    variant::{variantcontext::VariantContext, vcf::{VCFFileReader, VCFReader}},
    tribble::{
        index::{Index, IndexFactory},
        readers::TabixReader, CloseableTribbleIterator, Feature,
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

/// One borrowed query cursor per interval, retained between calls to next.
/// The compiler-generated state machine keeps that borrow scoped to the
/// current interval. This is a synchronous iterator, with no worker threads
/// or external executor. Each suspension delivers exactly one record.
pub(crate) fn queryVariants<'a>(
    reader: &'a mut VCFFileReader,
    intervals: &'a [SimpleInterval],
) -> impl Iterator<Item = std::io::Result<VariantContext>> + 'a {
    queryFeatures(reader, intervals, |r, q| {
        r.query(q.getContig(), q.getStart(), q.getEnd())
    })
}

/// Keep the reader borrowed between intervals for every supported Tribble codec.
pub(crate) fn queryFeatures<'a, R: ?Sized, F: Feature + 'a>(
    reader: &'a mut R,
    intervals: &'a [SimpleInterval],
    query: impl for<'b> Fn(
        &'b mut R,
        &SimpleInterval,
    ) -> std::io::Result<Box<dyn CloseableTribbleIterator<F> + 'b>>
    + 'a,
) -> impl Iterator<Item = std::io::Result<F>> + 'a {
    use std::{
        cell::Cell,
        future::{poll_fn, Future},
        rc::Rc,
        task::{Context, Poll, Waker},
    };
    let pending = Rc::new(Cell::new(None));
    let output = Rc::clone(&pending);
    let mut producer = Box::pin(async move {
        let mut previous = None;
        for interval in intervals {
            let mut cursor = query(reader, interval)?;
            for result in cursor.by_ref() {
                let record = result?;
                if !featureIsNovel(previous, record.getContig().unwrap_or_default(), record.getStart(), record.getEnd()) {
                    continue;
                }
                let mut next = Some(record);
                poll_fn(|context| {
                    if let Some(record) = next.take() {
                        output.set(Some(record));
                        context.waker().wake_by_ref();
                        Poll::Pending
                    } else {
                        Poll::Ready(())
                    }
                }).await;
            }
            cursor.close();
            previous = Some(interval);
        }
        Ok::<(), std::io::Error>(())
    });
    let mut done = false;
    std::iter::from_fn(move || {
        if done {
            return None;
        }
        let mut context = Context::from_waker(Waker::noop());
        match producer.as_mut().poll(&mut context) {
            Poll::Pending => pending.take().map(Ok),
            Poll::Ready(status) => {
                done = true;
                status.err().map(Err)
            }
        }
    })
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
