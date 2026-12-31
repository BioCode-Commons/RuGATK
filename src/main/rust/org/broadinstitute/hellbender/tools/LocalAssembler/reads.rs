//! Pair-aware traversal for LocalAssembler. Keep the original read order within
//! each pair and hand off only the base calls and their matching qualities.
use super::Read;
use crate::{
    failure::HtsResult,
    main_program::ToolUsage,
    pair_walker::{PairConsumer, PairWalker},
    queryname_sam::{exception, sam_error},
    read_constants::UNSET_POSITION,
    read_walker_native::{library::mate_unmapped, mapped, sam::ReadToolOptions},
};
use ruhtsjdk::htsjdk::samtools::{Cigar, CigarOperator, SAMRecord, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::cell::OnceCell;

#[derive(Clone, Copy)]
enum Trim {
    None,
    Start(usize),
    End(usize),
}

impl Trim {
    fn copy(self, values: &[u8]) -> HtsResult<Vec<u8>> {
        let kept = match self {
            Self::None => values,
            Self::Start(n) => values.get(n..).ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    format!("{n} > {}", values.len()),
                )
            })?,
            Self::End(n) => {
                let end = values.len().checked_sub(n).ok_or_else(|| {
                    exception(
                        "java.lang.IllegalArgumentException",
                        format!("0 > -{}", n - values.len()),
                    )
                })?;
                &values[..end]
            }
        };
        Ok(kept.to_vec())
    }

    fn extract(self, record: &SAMRecord) -> HtsResult<Read> {
        let bases = self.copy(
            record
                .tryGetReadBases()
                .map_err(sam_error)?
                .unwrap_or_default(),
        )?;
        let qualities = record
            .tryGetBaseQualities()
            .map_err(sam_error)?
            .unwrap_or_default();
        let quals = if qualities.is_empty() {
            Vec::new()
        } else {
            self.copy(qualities)?
        };
        Ok(Read { bases, quals })
    }
}

fn trim_clips(forward: &Cigar, reverse: &Cigar) -> HtsResult<(Trim, Trim)> {
    use CigarOperator::{M, S};
    let (Some(first), Some(tail), Some(head), Some(last)) = (
        forward.getFirstCigarElement(),
        forward.getLastCigarElement(),
        reverse.getFirstCigarElement(),
        reverse.getLastCigarElement(),
    ) else {
        return Err(exception(
            "java.lang.IndexOutOfBoundsException",
            "Index -1 out of bounds for length 0",
        ));
    };
    if (
        first.getOperator(),
        tail.getOperator(),
        head.getOperator(),
        last.getOperator(),
    ) == (M, S, S, M)
    {
        return Ok((
            Trim::End(tail.getLength() as usize),
            Trim::Start(head.getLength() as usize),
        ));
    }
    Ok((Trim::None, Trim::None))
}

fn trim_overruns(read: &SAMRecord, mate: &SAMRecord) -> HtsResult<(Trim, Trim)> {
    if !mapped(read)
        || !mapped(mate)
        || read.getReadNegativeStrandFlag() == mate.getReadNegativeStrandFlag()
    {
        return Ok((Trim::None, Trim::None));
    }
    // The upstream check uses the first record's annotated mate position.
    let mate_start = if mate_unmapped(read) {
        UNSET_POSITION
    } else {
        read.getMateAlignmentStart()
    };
    if read
        .getAlignmentStart()
        .wrapping_sub(mate_start)
        .wrapping_abs()
        > 1
    {
        return Ok((Trim::None, Trim::None));
    }
    let a = read.getCigar().map_err(sam_error)?;
    let b = mate.getCigar().map_err(sam_error)?;
    if a.getReferenceLength()
        .wrapping_sub(b.getReferenceLength())
        .wrapping_abs()
        > 1
    {
        return Ok((Trim::None, Trim::None));
    }
    if mate.getReadNegativeStrandFlag() {
        trim_clips(a, b)
    } else {
        let (forward, reverse) = trim_clips(b, a)?;
        Ok((reverse, forward))
    }
}

struct Input(Vec<Read>);
impl PairConsumer for Input {
    const FINAL_READ_ONLY: bool = true;
    fn apply(&mut self, read: SAMRecord, mate: SAMRecord) -> HtsResult<()> {
        let (first, second) = trim_overruns(&read, &mate)?;
        self.0.push(first.extract(&read)?);
        self.0.push(second.extract(&mate)?);
        Ok(())
    }
    fn applyUnpaired(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.0.push(Trim::None.extract(read)?);
        Ok(())
    }
}

/// The CRAM decoder materializes the entire indexed container before
/// testing interval overlap. A filtered SAMRecord cannot distinguish an
/// InsertBase ('i') from an Insertion ('I'), or see a clipped record
/// elsewhere in its container. Inspect only the matching CRAI spans, and
/// stop as soon as both optional feature classes are accounted for.
fn cram_features(
    input: &str,
    index: Option<&String>,
    regions: &[ruhtsjdk::htsjdk::samtools::QueryInterval],
) -> Option<(bool, bool)> {
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{
            cram::{build::CramSpanContainerIterator, structure::CompressorCache},
            seekablestream::SeekableFileStream,
            CRAMCRAIIndexer, SamFiles, ValidationStringency,
        },
    };
    use std::{collections::BTreeSet, fs::File, io::BufReader};
    let source = HtsPath::new(input).ok()?;
    let path = source.toPath().ok()?;
    let index_path = match index {
        Some(name) => HtsPath::new(name).ok()?.toPath().ok()?.to_path_buf(),
        None => SamFiles::findIndexWithWarning(path, |_| {})?,
    };
    let directory =
        CRAMCRAIIndexer::readIndex(BufReader::new(File::open(index_path).ok()?)).ok()?;
    let mut offsets = BTreeSet::new();
    for e in directory.getCRAIEntries() {
        let start = e.getAlignmentStart();
        let end = start.saturating_add(e.getAlignmentSpan().saturating_sub(1));
        if regions.iter().any(|q| {
            q.referenceIndex == e.getSequenceId()
                && (q.end <= 0 || start <= q.end)
                && end >= q.start
        }) {
            let offset = e.getContainerStartByteOffset();
            if !(0..=(i64::MAX >> 16)).contains(&offset) {
                return None;
            }
            offsets.insert(offset << 16);
        }
    }
    // The iterator interprets these as virtual file pointers. The low
    // bits give a nonempty span without crossing into the next container.
    let spans: Vec<_> = offsets.into_iter().flat_map(|p| [p, p + 1]).collect();
    if spans.is_empty() {
        return None;
    }
    let input = SeekableFileStream::new(path).ok()?;
    let mut cache = CompressorCache::new();
    let (mut clip, mut insertion) = (false, false);
    for c in CramSpanContainerIterator::fromFileSpan(input, &spans).ok()? {
        for slice in c.ok()?.getSlices() {
            for record in slice
                .deserializeCRAMRecords(&mut cache, ValidationStringency::SILENT)
                .ok()?
            {
                for op in record.getReadFeatures() {
                    match op.getOperator() as u8 {
                        b'H' => clip = true,
                        b'I' => insertion = true,
                        _ => continue,
                    }
                    if clip && insertion {
                        return Some((true, true));
                    }
                }
            }
        }
    }
    Some((clip, insertion))
}

pub(super) struct ReadBatch {
    pub reads: Vec<Read>,
    pub region_size: i32,
    pub multiple_intervals: bool,
    pub processed: usize,
    pub cram: Option<super::identity::CramProfile>,
}

pub(super) fn collect(
    args: &ParsedArguments<'_>,
    options: ReadToolOptions,
    pair_padding: i32,
) -> HtsResult<ReadBatch> {
    // PairWalker retains a view of the original intervals and their dictionary.
    // The read source queries the expanded intervals, using the same dictionary.
    let dictionary = OnceCell::<SAMSequenceDictionary>::new();
    let mut walker = PairWalker::new(Input(Vec::new()));
    walker.intervalPadding = pair_padding;
    let mut region_size = 0i32;
    let mut multiple_intervals = false;
    let traversal =
        options.open_with_intervals(args, ToolUsage::LocalAssembler, |intervals, dict| {
            multiple_intervals = intervals.len() > 1;
            let padded = walker
                .transformTraversalIntervals(&intervals, dictionary.get_or_init(|| dict.clone()))?;
            region_size = padded
                .iter()
                .fold(0i32, |sum, i| sum.wrapping_add(i.size()));
            Ok(padded)
        })?;
    // ProgressMeter observes accepted reads before PairWalker discards
    // unmatched reads in the padding outside the requested intervals.
    let processed = std::cell::Cell::new(0usize);
    let inputs = args.values("input");
    let is_cram = traversal.source.has_cram;
    let query = if is_cram {
        traversal.regions.clone()
    } else {
        Vec::new()
    };
    let saw_unmapped = std::cell::Cell::new(false);
    let state = &mut walker;
    traversal.traverse_partial(
        args,
        move |_| Ok(state),
        |read| {
            if is_cram && read.getReadUnmappedFlag() {
                saw_unmapped.set(true);
            }
            Ok(())
        },
        |w, r| {
            processed.set(processed.get() + 1);
            w.apply(r)
        },
        |_| Ok(()),
        |_, _| false,
    )?;
    let incomplete = walker.onTraversalSuccess()?;
    if incomplete > 0 && crate::command_line_program_native::infoEnabled() {
        eprintln!("There were {incomplete} incomplete pairs.");
    }
    let cram = is_cram.then(|| {
        // A merged dictionary or a BAI may not provide slice metadata.
        // Preserve the existing full-reader profile for those inputs. The
        // authoritative traversal above owns all input validation/errors.
        let features = match inputs {
            [input] => cram_features(input, args.values("read-index").first(), &query),
            _ => None,
        };
        let (hard_clip, insertion) = features.unwrap_or((true, true));
        super::identity::CramProfile {
            hard_clip,
            insertion,
            unmapped: saw_unmapped.get(),
        }
    });
    Ok(ReadBatch {
        reads: walker.consumer.0,
        region_size,
        multiple_intervals,
        processed: processed.get(),
        cram,
    })
}
