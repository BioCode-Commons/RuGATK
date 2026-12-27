//! GATK's INFO callback for HTSJDK progress reporting.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{
    util::{AbstractProgressLogger, ProgressLoggerInterface},
    SAMRecord,
};
use std::ops::{Deref, DerefMut};

pub struct ProgressLogger<'a>(AbstractProgressLogger<'a>);

impl<'a> ProgressLogger<'a> {
    pub fn new(logger: impl FnMut(&str) + Send + 'a) -> Self {
        Self::withFrequency(logger, 1_000_000).expect("The default logging period is nonzero")
    }

    pub fn withFrequency(
        logger: impl FnMut(&str) + Send + 'a,
        n: i32,
    ) -> Result<Self, &'static str> {
        Self::withVerb(logger, n, "Processed")
    }

    pub fn withVerb(
        logger: impl FnMut(&str) + Send + 'a,
        n: i32,
        verb: &str,
    ) -> Result<Self, &'static str> {
        Self::withNoun(logger, n, verb, "records")
    }

    pub fn withNoun(
        mut logger: impl FnMut(&str) + Send + 'a,
        n: i32,
        verb: &str,
        noun: &str,
    ) -> Result<Self, &'static str> {
        AbstractProgressLogger::new(noun, verb, n, move |message| {
            Self::log(&mut logger, message)
        })
        .map(Self)
    }

    fn log(logger: &mut impl FnMut(&str), message: &[&str]) {
        logger(&message.concat());
    }
}

impl<'a> Deref for ProgressLogger<'a> {
    type Target = AbstractProgressLogger<'a>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for ProgressLogger<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
impl ProgressLoggerInterface for ProgressLogger<'_> {
    fn recordPosition(&mut self, chrom: Option<&str>, position: i32) -> bool {
        self.0.recordPosition(chrom, position)
    }
    fn record(&mut self, record: &SAMRecord) -> bool {
        self.0.record(record)
    }
    fn reset(&mut self) {
        self.0.reset();
    }
}
