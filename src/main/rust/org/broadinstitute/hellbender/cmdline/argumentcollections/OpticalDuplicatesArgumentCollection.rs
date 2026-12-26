#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_core::picard::sam::{
    markduplicates::util::optical_duplicate_finder::OpticalDuplicateFinder,
    util::read_name_parser::ReadNameParser,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(crate) const ARGUMENTS: [Spec<'static>; 2] = [
    Spec::new("read-name-regex", "", false, false),
    Spec::new("optical-duplicate-pixel-distance", "", false, false),
];

pub(crate) fn finder(args: &ParsedArguments) -> HtsResult<OpticalDuplicateFinder> {
    let distance = if let Some(raw) = args.get("optical-duplicate-pixel-distance") {
        parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!(
            "Argument optical-duplicate-pixel-distance has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?
    } else {
        OpticalDuplicateFinder::DEFAULT_OPTICAL_DUPLICATE_DISTANCE
    };
    let regex = match args.get("read-name-regex") {
        None => Some(ReadNameParser::DEFAULT_READ_NAME_REGEX),
        Some("null") => None,
        other => other,
    };
    Ok(OpticalDuplicateFinder::with_distance(
        regex, distance, false,
    ))
}
