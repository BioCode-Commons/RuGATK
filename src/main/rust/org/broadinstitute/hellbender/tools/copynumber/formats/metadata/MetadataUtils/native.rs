//! Sample identity shared by the TSV codec and copy-number collections.
#![allow(non_snake_case)]
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;

pub(crate) fn readSampleName(header: &SAMFileHeader) -> HtsResult<Option<&str>> {
    let groups = header.getReadGroups();
    let Some(first) = groups.first() else {
        return Err(illegalArgument("The collection is empty: The input header does not contain any read groups.  Cannot determine a sample name."));
    };
    let name = first.getSample();
    // Preserve Java Stream.distinct order on the error path, including null.
    if groups[1..].iter().any(|group| group.getSample() != name) {
        let mut names = Vec::new();
        for group in groups {
            let next = group.getSample();
            if !names.contains(&next) {
                names.push(next);
            }
        }
        let names = names
            .into_iter()
            .map(Option::unwrap_or_default)
            .collect::<Vec<_>>();
        return Err(illegalArgument(format!(
            "The input header contains more than one unique sample name: {}",
            names.join(", ")
        )));
    }
    Ok(name)
}
