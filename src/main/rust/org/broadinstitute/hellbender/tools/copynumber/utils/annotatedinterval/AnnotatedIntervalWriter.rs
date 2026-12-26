#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_header::AnnotatedIntervalHeader,
};

pub trait AnnotatedIntervalWriter {
    fn writeHeader(&mut self, header: &AnnotatedIntervalHeader) -> HtsResult<()>;
    fn close(&mut self) -> HtsResult<()>;
    fn add(&mut self, interval: &AnnotatedInterval) -> HtsResult<()>;
}
