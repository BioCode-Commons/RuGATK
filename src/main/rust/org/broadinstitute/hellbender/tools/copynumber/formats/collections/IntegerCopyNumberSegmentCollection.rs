#![allow(non_snake_case)]
use crate::{
    abstract_sample_locatable_collection::AbstractSampleLocatableCollection,
    copy_number_formats_utils::{floating, formatDouble, integer},
    failure::HtsResult,
    integer_copy_number_segment::IntegerCopyNumberSegment as Segment,
    integer_copy_number_state::IntegerCopyNumberState as State,
    simple_interval::SimpleInterval,
};
use std::{io::Write, path::Path};

pub type IntegerCopyNumberSegmentCollection = AbstractSampleLocatableCollection<Segment>;
impl IntegerCopyNumberSegmentCollection {
    pub const COLUMNS: [&'static str; 10] = [
        "CONTIG",
        "START",
        "END",
        "NUM_POINTS",
        "CALL_COPY_NUMBER",
        "BASELINE_COPY_NUMBER",
        "QUALITY_SOME_CALLED",
        "QUALITY_ALL_CALLED",
        "QUALITY_START",
        "QUALITY_END",
    ];
    pub(crate) fn decode(interval: SimpleInterval, row: &[&str]) -> HtsResult<Segment> {
        let numPoints = integer(row[0])?;
        let call = integer(row[1])?;
        let baseline = integer(row[2])?;
        Segment::new(
            interval,
            State::new(call)?,
            State::new(baseline)?,
            numPoints,
            floating(row[3])?,
            floating(row[4])?,
            floating(row[5])?,
            floating(row[6])?,
        )
    }
    pub(crate) fn encode(r: &Segment, w: &mut impl Write) -> std::io::Result<()> {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.getContig(),
            r.getStart(),
            r.getEnd(),
            r.getNumPoints(),
            r.getCallIntegerCopyNumberState().getCopyNumber(),
            r.getBaselineIntegerCopyNumberState().getCopyNumber(),
            formatDouble(r.getQualitySomeCalled()),
            formatDouble(r.getQualityAllCalled()),
            formatDouble(r.getQualityStart()),
            formatDouble(r.getQualityEnd())
        )
    }
    pub fn fromFile(path: &Path) -> HtsResult<Self> {
        let columns: [&str; 7] = std::array::from_fn(|i| Self::COLUMNS[3 + i]);
        Self::read(path, columns, Self::decode)
    }
    pub fn write(&self, path: &Path) -> HtsResult<()> {
        self.writeRecords(path, true, &Self::COLUMNS, Self::encode)
    }
}
