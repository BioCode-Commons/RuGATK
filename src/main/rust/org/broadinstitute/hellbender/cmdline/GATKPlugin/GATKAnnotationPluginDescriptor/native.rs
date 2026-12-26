//! Descriptor validation for native commands that enable named annotations
//! and groups. Registered names whose computations are not implemented
//! remain the responsibility of the calling annotation engine.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_annotation_registry::ANNOTATIONS,
};
use rupicard_jdk::java::util::hash_set::HashSet;

fn hashOrder(names: Vec<String>) -> HtsResult<String> {
    let unsupported = || Failure(69, "Unsupported Java hash set tree for annotation names".into());
    let items = HashSet::fromCollection(names).map_err(|_| unsupported())?;
    let ordered = items.iter().map_err(|_| unsupported())?.cloned().collect::<Vec<_>>();
    Ok(ordered.join(", "))
}

fn validateDuplicates(names: &[String], action: &str) -> HtsResult<()> {
    let duplicates = names
        .iter()
        .enumerate()
        .filter_map(|(i, name)| names[..i].contains(name).then_some(name))
        .cloned()
        .collect::<Vec<_>>();
    if !duplicates.is_empty() {
        let duplicates = hashOrder(duplicates)?;
        return Err(Failure(
            1,
            format!("Illegal argument value: The annotation(s) are {action} more than once: {duplicates}"),
        ));
    }
    Ok(())
}

pub(crate) fn validateAndResolvePlugins(
    enabled: &[String],
    disabled: &[String],
    groups: &[String],
) -> HtsResult<()> {
    validateDuplicates(enabled, "enabled")?;
    validateDuplicates(disabled, "disabled")?;
    if !disabled.is_empty() {
        if enabled.iter().any(|name| disabled.contains(name)) {
            // The descriptor constructs the full enabled HashSet before retainAll.
            let unsupported = || Failure(69, "Unsupported Java hash set tree for annotation names".into());
            let set = HashSet::fromCollection(enabled.iter().cloned()).map_err(|_| unsupported())?;
            let bad = set.iter().map_err(|_| unsupported())?
                .filter(|name| disabled.contains(name))
                .cloned().collect::<Vec<_>>().join(", ");
            return Err(Failure(1, format!("The annotation(s): {bad} are both enabled and disabled")));
        }
        for name in disabled {
            if !ANNOTATIONS.iter().any(|(known, _)| *known == name) {
                return Err(Failure(1, format!("Illegal argument value: Disabled annotation ({name}) does not exist")));
            }
        }
        // Barclay asks about argument owners even when the option uses its
        // default. RMSMappingQuality owns --allow-old-rms-mapping-quality-
        // annotation-data and belongs to the tool's StandardAnnotation group.
        for name in disabled {
            if name == "RMSMappingQuality" {
                return Err(Failure(
                    1,
                    format!("Values were supplied for ({name}) that is also disabled"),
                ));
            }
        }
    }
    for name in enabled {
        if !ANNOTATIONS.iter().any(|(known, _)| *known == name) {
            return Err(Failure(1, format!("Unrecognized annotation name: {name}")));
        }
    }
    for group in groups {
        if !ANNOTATIONS.iter().any(|(_, list)| list.contains(&group.as_str())) {
            return Err(Failure(1, format!("Unrecognized annotation group name: {group}")));
        }
    }
    Ok(())
}
