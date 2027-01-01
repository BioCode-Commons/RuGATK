//! FeatureIntervalIterator.java. Queries use the on-disk feature index.
//! Only records overlapping the immediately preceding query are duplicates.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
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

/// RuHTSJDK transports unchecked decoder exceptions inside io::Error.
/// Preserve the concrete Java class through the tool's exit boundary.
#[cold]
#[track_caller]
pub(crate) fn recordFailure(error: &std::io::Error) -> Option<Failure> {
    use ruhtsjdk::htsjdk::{
        samtools::util::RuntimeIOException, tribble::TribbleException, variant::vcf::VCFCodecError,
    };
    let cause = error.get_ref()?;
    let class = if let Some(tribble) = cause.downcast_ref::<TribbleException>() {
        tribble.getClassName()
    } else if let Some(codec) = cause.downcast_ref::<VCFCodecError>() {
        codec.className()
    } else if cause.is::<RuntimeIOException>() {
        "htsjdk.samtools.util.RuntimeIOException"
    } else {
        return None;
    };
    let mut failure = crate::queryname_sam::exception(class, cause);
    if let Some(parent) = cause.source() {
        append_cause(&mut failure.1, parent);
    }
    Some(failure)
}

/// A malformed header reaches FeatureDataSource during reader construction.
/// File discovery and index lookup still use their ordinary user diagnostics.
#[cold]
pub(crate) fn drivingHeaderError(path: &Path, error: std::io::Error) -> Failure {
    use ruhtsjdk::htsjdk::tribble::TribbleException;
    if error.get_ref().is_some_and(|cause| cause.is::<TribbleException>())
        && error.to_string().starts_with("Unable to parse header with error:")
    {
        crate::multi_variant_walker_native::featureReaderError(path, error)
    } else {
        user(error)
    }
}

/// Propagate unchecked decoding failures from local VCF traversal.
/// The reader internally uses a URI. The driving feature reports a path.
#[cold]
pub(crate) fn drivingRecordError(path: Option<&Path>, mut error: std::io::Error) -> Failure {
    use ruhtsjdk::htsjdk::tribble::TribbleException;
    if let (Some(path), Some(cause)) = (path, error.get_mut().and_then(|e| e.downcast_mut::<TribbleException>())) {
        let source = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
        cause.setSource(Some(&source.to_string_lossy()));
        return queryFailure(error);
    }
    user(error)
}

#[cold]
pub(crate) fn queryFailure(error: std::io::Error) -> Failure {
    recordFailure(&error).unwrap_or_else(|| user(error))
}

pub(crate) fn append_cause(message: &mut String, e: &(dyn std::error::Error + 'static)) {
    use ruhtsjdk::htsjdk::{tribble::TribbleException, variant::vcf::VCFCodecError};
    if let Some(io) = e.downcast_ref::<std::io::Error>() {
        if let Some(cause) = io.get_ref() {
            return append_cause(message, cause);
        }
    }
    if let Some(tribble) = e.downcast_ref::<TribbleException>() {
        let detail = tribble;
        message.push_str(&format!(
            "\nCaused by: {}: {}",
            detail.getClassName(),
            detail
        ));
    } else if let Some(codec) = e.downcast_ref::<VCFCodecError>() {
        message.push_str(&format!("\nCaused by: {}: {}", codec.className(), codec));
    } else {
        message.push_str(&format!("\nCaused by: {e}"));
    }
    if let Some(cause) = e.source() {
        append_cause(message, cause);
    }
}

/// Visit a single driving VCF with one pending feature. Each cursor is
/// closed before the next query starts, including on early failure.
pub(crate) fn traverseVariants(
    reader: &mut VCFFileReader,
    intervals: &[SimpleInterval],
    mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
) -> HtsResult<()> {
    // FeatureDataSource.setIntervalsForTraversal clears an empty bound.
    // In particular an unbounded input does not require an index.
    if intervals.is_empty() {
        let mut cursor = reader.iterator().map_err(user)?;
        let status = cursor.by_ref().try_for_each(|row| apply(row.map_err(user)?));
        cursor.close();
        return status;
    }
    let mut previous = None;
    let mut nextFeature = None;
    for interval in intervals {
        let mut cursor = reader.query(
            interval.getContig(), interval.getStart(), interval.getEnd(),
        ).map_err(queryFailure)?;
        let status = cursor.by_ref().try_for_each(|row| -> HtsResult<()> {
            let candidate = row.map_err(queryFailure)?;
            if featureIsNovel(previous, candidate.getContig(), candidate.getStart(), candidate.getEnd()) {
                // next() loads the following novel feature before it
                // returns the current one, even across empty intervals.
                if let Some(current) = nextFeature.replace(candidate) {
                    apply(current)?;
                }
            }
            Ok(())
        });
        cursor.close();
        status?;
        previous = Some(interval);
    }
    if let Some(last) = nextFeature {
        apply(last)?;
    }
    Ok(())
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
    // An error in a different input can stop the merge while this
    // producer is suspended. Close its current interval on that path too.
    struct Active<'a, F: Feature>(Box<dyn CloseableTribbleIterator<F> + 'a>);
    impl<F: Feature> Drop for Active<'_, F> {
        fn drop(&mut self) {
            self.0.close();
        }
    }
    let pending = Rc::new(Cell::new(None));
    let output = Rc::clone(&pending);
    let mut producer = Box::pin(async move {
        let mut previous = None;
        for interval in intervals {
            let mut cursor = Active(query(reader, interval)?);
            for result in cursor.0.by_ref() {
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
