//! Descriptor validation for native commands that enable named annotations
//! and groups. Registered names whose computations are not implemented
//! remain the responsibility of the calling annotation engine.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_annotation_registry::{annotation::{Annotation, StandardAnnotation}, ANNOTATIONS},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::util::hash_set::BorrowedStringSet;

/// As in isDependentArgumentAllowed, evaluate explicit names, requested
/// groups and the tool's StandardAnnotation group before applying exclusions.
/// A disabled owner is diagnosed separately by validateAndResolvePlugins.
fn isDependentArgumentAllowed(args: &ParsedArguments<'_>, name: &str) -> bool {
    isEnabledBeforeExclusions(args, name, &[StandardAnnotation::NAME])
}

fn isEnabledBeforeExclusions(args: &ParsedArguments<'_>, name: &str, defaults: &[&str]) -> bool {
    args.values("annotation").iter().any(|n| n == name)
        || ANNOTATIONS.iter().any(|(known, groups)| {
            *known == name && (defaults.iter().any(|g| groups.contains(g))
                || args.values("annotation-group").iter().any(|g| groups.contains(&g.as_str())))
        })
}

const MODE: &str = "assembly-complexity-reference-mode";
const PRIOR: &str = "dirichlet-prior-pseudo-count";
const KEEP: &str = "dirichlet-keep-prior-in-count";
const DECAY: &str = "pseudo-count-weight-decay-rate";
const PARENT_GQ: &str = "denovo-parent-gq-threshold";
const DEPTH: &str = "denovo-depth-threshold";

/// The two joint callers have no haplotype or read likelihoods. Their
/// dependent options still participate in argument validation and the
/// command line recorded by the writer, in Barclay declaration order.
pub(crate) fn jointArgumentDefaults(
    args: &ParsedArguments<'_>,
) -> [(&'static str, Option<&'static str>); 7] {
    let assembly = isDependentArgumentAllowed(args, "AssemblyComplexity");
    let pseudo = isDependentArgumentAllowed(args, "AllelePseudoDepth");
    let deNovo = isDependentArgumentAllowed(args, "PossibleDeNovo");
    [
        (MODE, assembly.then_some("false")),
        ("allow-old-rms-mapping-quality-annotation-data", Some("false")),
        (PRIOR, pseudo.then_some("1.0")),
        (KEEP, pseudo.then_some("false")),
        (DECAY, pseudo.then_some("1.0")),
        (PARENT_GQ, deNovo.then_some("20")),
        (DEPTH, deNovo.then_some("0")),
    ]
}

pub(crate) fn validateJointArguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    use rupicard_jdk::java::lang::{double, j_str::JStr};
    // Barclay constructs and range-checks values before checking owners.
    for key in [PRIOR, DECAY] {
        let Some(raw) = args.get(key) else { continue };
        if raw == "null" {
            return Err(Failure(1, format!(
                "Illegal argument value: Argument '{key}' is not a nullable argument type."
            )));
        }
        let value = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
        )))?;
        if key == DECAY && value < 0.0 {
            return Err(Failure(1, format!(
                "Argument {key} has a bad value: {}. minimum allowed value 0.0",
                double::toString(value)
            )));
        }
    }
    for key in [PARENT_GQ, DEPTH] {
        let Some(raw) = args.get(key) else { continue };
        if raw == "null" {
            return Err(Failure(1, format!(
                "Illegal argument value: Argument '{key}' is not a nullable argument type."
            )));
        }
        rupicard_jdk::java::lang::integer::parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
        )))?;
    }
    for key in [MODE, PRIOR, KEEP, DECAY, PARENT_GQ, DEPTH] {
        let owner = match key {
            MODE => "AssemblyComplexity",
            PARENT_GQ | DEPTH => "PossibleDeNovo",
            _ => "AllelePseudoDepth",
        };
        if args.has(key) && !isDependentArgumentAllowed(args, owner) {
            return Err(Failure(1, format!(
                "Argument \"/{key}\" is only valid when the argument \"{owner}\" is specified"
            )));
        }
    }
    Ok(())
}

fn validateDuplicates(names: &[String], action: &str) -> HtsResult<()> {
    let duplicates = crate::utils::getDuplicatedItems(names);
    if !duplicates.is_empty() {
        let duplicates = duplicates.join(", ");
        return Err(Failure(
            1,
            format!("Illegal argument value: The annotation(s) are {action} more than once: {duplicates}"),
        ));
    }
    Ok(())
}

// Barclay resolves descriptors before CommandLineProgram applies --verbosity.
// These parse-time warnings are visible even with --QUIET --verbosity ERROR.
pub(crate) fn warning(source: &str, message: std::fmt::Arguments<'_>) {
    use ruhtsjdk::htsjdk::samtools::util::LogLevel;
    crate::logging_utils::LoggingUtils::logDuringParsing(LogLevel::WARNING, source, message);
}

pub(crate) fn validateAndResolvePlugins(
    enabled: &[String],
    disabled: &[String],
    groups: &[String],
) -> HtsResult<()> {
    validateWithDefaults(enabled, disabled, groups, &[StandardAnnotation::NAME])
}

/// Resolve the actual tool groups rather than assuming the joint caller's
/// sole StandardAnnotation group. HC additionally defaults StandardHCAnnotation.
pub(crate) fn annotationNamesWithDefaults(
    args: &ParsedArguments<'_>, defaultGroups: &[&str],
) -> HtsResult<Vec<&'static str>> {
    let enabled = args.values("annotation");
    let disabled = args.values("annotations-to-exclude");
    let groups = args.values("annotation-group");
    validateWithDefaults(enabled, disabled, groups, defaultGroups)?;
    let all = args.get("enable-all-annotations") == Some("true");
    let defaults = args.get("disable-tool-default-annotations") != Some("true");
    Ok(ANNOTATIONS.iter().filter_map(|&(name, memberships)| {
        ((all || enabled.iter().any(|n| n == name)
            || groups.iter().any(|g| memberships.contains(&g.as_str()))
            || (defaults && defaultGroups.iter().any(|g| memberships.contains(g))))
            && !disabled.iter().any(|n| n == name)).then_some(name)
    }).collect())
}

/// VariantAnnotator has neither individual defaults nor default groups.
/// Barclay checks dependent argument owners before resolving exclusions.
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn variantArgumentAllowed(args: &ParsedArguments<'_>, name: &str) -> bool {
    isEnabledBeforeExclusions(args, name, &[])
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn warnArgument(message: &str) {
    warning("NamedArgumentDefinition", format_args!("{message}"));
}

/// The discovery registry is in the same simple-name order as the upstream
/// TreeSet. Only the resolved annotations require a native implementation.
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn variantAnnotationNames(args: &ParsedArguments<'_>) -> HtsResult<Vec<&'static str>> {
    let enabled = args.values("annotation");
    let disabled = args.values("annotations-to-exclude");
    let groups = args.values("annotation-group");
    validateWithDefaults(enabled, disabled, groups, &[])?;
    let all = args.get("enable-all-annotations") == Some("true");
    let mut resolved = Vec::new();
    if all || !enabled.is_empty() || !groups.is_empty() {
        for &(name, memberships) in ANNOTATIONS {
            if (all || enabled.iter().any(|n| n == name)
                || groups.iter().any(|g| memberships.contains(&g.as_str())))
                && !disabled.iter().any(|n| n == name)
            {
                resolved.push(name);
            }
        }
    }
    Ok(resolved)
}

fn validateWithDefaults(
    enabled: &[String],
    disabled: &[String],
    groups: &[String],
    defaultGroups: &[&str],
) -> HtsResult<()> {
    const LOGGER: &str = "GATKAnnotationPluginDescriptor";
    validateDuplicates(enabled, "enabled")?;
    validateDuplicates(disabled, "disabled")?;
    if !disabled.is_empty() {
        if enabled.iter().any(|name| disabled.contains(name)) {
            // The descriptor constructs the full enabled HashSet before retainAll.
            let set = BorrowedStringSet::fromCollection(enabled.iter().map(String::as_str));
            let bad = set.iter()
                .filter(|&name| disabled.iter().any(|n| n == name))
                .collect::<Vec<_>>().join(", ");
            return Err(Failure(1, format!("The annotation(s): {bad} are both enabled and disabled")));
        }
        for name in disabled {
            if !ANNOTATIONS.iter().any(|(known, _)| *known == name) {
                return Err(Failure(1, format!("Illegal argument value: Disabled annotation ({name}) does not exist")));
            }
            // These tools declare no individual defaults. Membership
            // in a default group does not suppress the descriptor's warning.
            warning(LOGGER, format_args!("Disabled annotation ({name}) is not enabled by this tool"));
        }
    }
    // Java intersects a set of tool defaults with user groups, so a repeated
    // request for the sole default group produces just one warning.
    for &group in defaultGroups {
        if groups.iter().any(|g| g == group) {
            warning(LOGGER, format_args!("Redundant enabled annotation group ({group}) is enabled for this tool by default"));
        }
    }
    if !disabled.is_empty() {
        // isDependentArgumentAllowed records argument owners even for
        // options supplied by default. The joint callers declare the
        // StandardAnnotation group, not individual default annotations.
        // As in the descriptor, exclusions are checked in command-line order.
        for name in disabled {
            let owner = matches!(name.as_str(), "RMSMappingQuality" | "AllelePseudoDepth"
                | "AssemblyComplexity" | "PossibleDeNovo");
            if owner && ANNOTATIONS.iter().any(|(known, interfaces)| {
                *known == name && (defaultGroups.iter().any(|g| interfaces.contains(g))
                    || groups.iter().any(|group| interfaces.contains(&group.as_str())))
            }) {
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
