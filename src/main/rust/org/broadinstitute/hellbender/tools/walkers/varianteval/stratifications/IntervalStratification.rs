//! Stratification is a feature query over the complete variant span and
//! independent of the intervals used to limit traversal.
use super::*;
use crate::required_interval_argument_collection::checkIndex;
use ruhtsjdk::htsjdk::{
    tribble::{
        bed::BEDCodec, AbstractFeatureReader, AsciiFeatureCodec, Feature, FeatureReader,
        IntervalList::IntervalListCodec,
    },
    variant::vcf::VCFCodec,
};
use std::collections::VecDeque;
pub(super) const ALL: [&str; 3] = ["all", "overlaps.intervals", "outside.intervals"];
pub(super) fn getRelevantStates(eval: Option<&VC>, overlapping: bool) -> [Option<&'static str>; 2] {
    if eval.is_none() {
        return [None; 2];
    }
    [Some(ALL[0]), Some(ALL[if overlapping { 1 } else { 2 }])]
}

pub(super) trait Source {
    fn overlaps(&mut self, eval: &VC) -> HtsResult<bool>;
    fn close(&mut self) -> HtsResult<()>;
}
struct Intervals<R: Feature, H> {
    reader: Box<dyn FeatureReader<Record = R, Header = H>>,
    name: String,
    indexed: bool,
    contig: String,
    start: i32,
    end: i32,
    cache: VecDeque<(i32, i32)>,
}
impl<R: Feature, H> Source for Intervals<R, H> {
    fn overlaps(&mut self, eval: &VC) -> HtsResult<bool> {
        if !self.indexed {
            return Err(user(format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",self.name)));
        }
        let (contig, start, end) = (eval.getContig(), eval.getStart(), eval.getEnd());
        if self.contig != contig || start < self.start || self.end < end {
            self.cache.clear();
            self.contig.clear();
            self.contig.push_str(contig);
            self.end = end.checked_add(1000).ok_or_else(|| {
                crate::queryname_sam::exception("java.lang.ArithmeticException", "integer overflow")
            })?;
            let mut iter = self.reader.query(contig, start, self.end).map_err(user)?;
            for item in iter.by_ref() {
                let feature = item.map_err(user)?;
                self.cache.push_back((feature.getStart(), feature.getEnd()));
            }
            iter.close();
        }
        self.start = start;
        while self.cache.front().is_some_and(|&(_, stop)| stop < start) {
            self.cache.pop_front();
        }
        Ok(self.cache.front().is_some_and(|&(begin, _)| begin <= end))
    }
    fn close(&mut self) -> HtsResult<()> {
        self.reader.close().map_err(user)
    }
}
fn open<C: AsciiFeatureCodec + 'static>(
    raw: &str,
    tag: Option<&str>,
    codec: C,
) -> HtsResult<Box<dyn Source>> {
    let mut reader =
        AbstractFeatureReader::getFeatureReaderWithRequirement(raw, codec, false).map_err(user)?;
    let indexed = reader.hasIndex().map_err(user)?;
    checkIndex(raw, tag, indexed)?;
    Ok(Box::new(Intervals {
        reader,
        name: raw.to_owned(),
        indexed,
        contig: String::new(),
        start: 0,
        end: 0,
        cache: VecDeque::new(),
    }))
}
pub(super) fn new(args: &ParsedArguments, required: bool) -> HtsResult<Option<Box<dyn Source>>> {
    let Some(raw) = args.get("strat-intervals") else {
        if required {
            return Err(Failure(1,"Argument stratIntervals was missing: Must be provided when IntervalStratification is enabled".into()));
        }
        return Ok(None);
    };
    let spec = HtsPath::new(raw).map_err(user)?;
    if !spec.toPath().map_err(user)?.try_exists().map_err(user)? {
        return Err(user(format!(
            "Couldn't read file {}. Error was: It doesn't exist.",
            spec.getURIString()
        )));
    }
    let tag = args
        .tags("strat-intervals")
        .first()
        .and_then(Option::as_deref);
    let lower = raw.to_ascii_lowercase();
    let name = lower
        .strip_suffix(".gz")
        .or_else(|| lower.strip_suffix(".bgz"))
        .unwrap_or(&lower);
    let source = if name.ends_with(".vcf") {
        open(raw, tag, VCFCodec::new())?
    } else if name.ends_with(".bed") {
        open(raw, tag, BEDCodec::new())?
    } else if name.ends_with(".interval_list") {
        open(raw, tag, IntervalListCodec::new())?
    } else {
        return Err(Failure(
            69,
            "Only VCF, BED and interval_list stratification tracks are supported in this build."
                .into(),
        ));
    };
    Ok(Some(source))
}
