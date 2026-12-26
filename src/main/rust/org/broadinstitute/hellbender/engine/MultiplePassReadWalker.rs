//! A fresh read source, traversal bounds and filter state for each pass.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, read_walker_native::sam::traverse_with_transform};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) fn forEachRead<T>(
    args: &ParsedArguments<'_>,
    defaults: &'static [&'static str],
    state: &mut Option<T>,
    start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
    pre: impl Fn(&mut SAMRecord) -> HtsResult<()> + Copy,
    consume: impl Fn(&mut T, SAMRecord) -> HtsResult<()> + Copy,
) -> HtsResult<()> {
    traverse_with_transform(args, defaults, |header| {
        if state.is_none() {
            *state = Some(start(header)?);
        }
        state.as_mut().ok_or_else(|| "Missing traversal state".into())
    }, pre, |state, read| consume(*state, read), |_| Ok(()))
}
