//! RefSeq transcript fields have one-based closed intervals.
use crate::simple_interval::{Locatable, SimpleInterval};

pub trait RefSeqTranscript: Locatable {
    fn getTranscriptId(&self) -> &str;
    fn getStrand(&self) -> i32;
    fn getLocation(&self) -> &SimpleInterval;
    fn getCodingLocation(&self) -> &SimpleInterval;
    fn getGeneName(&self) -> &str;
    fn getExons(&self) -> &[SimpleInterval];
}
