#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::{integer, ApplyBQSRUniqueArgumentCollection},
    failure::{Failure, HtsResult},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
pub(crate) const ARGUMENTS: [Spec<'static>; 2] = [
    Spec::new("preserve-qscores-less-than", "", false, false),
    Spec::new("use-original-qualities", "OQ", true, false),
];
pub(crate) struct ApplyBQSRArgumentCollection {
    pub(crate) unique: ApplyBQSRUniqueArgumentCollection,
    pub(crate) PRESERVE_QSCORES_LESS_THAN: i32,
    pub(crate) useOriginalBaseQualities: bool,
}
impl ApplyBQSRArgumentCollection {
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let preserve = integer(
            "preserve-qscores-less-than",
            args.get("preserve-qscores-less-than").unwrap_or("6"),
        )?;
        if preserve < 0 {
            return Err(Failure(1,format!("Argument preserve-qscores-less-than has a bad value: {preserve}. minimum allowed value 0")));
        }
        Ok(Self {
            unique: ApplyBQSRUniqueArgumentCollection::new(args)?,
            PRESERVE_QSCORES_LESS_THAN: preserve,
            useOriginalBaseQualities: args.get("use-original-qualities") == Some("true"),
        })
    }
}
