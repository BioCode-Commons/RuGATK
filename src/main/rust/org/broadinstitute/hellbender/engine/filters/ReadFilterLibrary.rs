//! ReadFilterLibrary predicates used by the native ReadWalker.
use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
use super::{
    bad_record, fragment_length_filter::FragmentLengthReadFilter, getLength, number,
    read_length_filter::ReadLengthReadFilter, unsupported, wellformed, Failure, HtsResult,
    ParsedArguments, SAMRecord, SAMSequenceDictionary, Spec,
};
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMTag};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::collections::HashSet;

#[path = "AlignmentAgreesWithHeaderReadFilter.rs"]
mod alignment_agrees;
#[path = "AmbiguousBaseReadFilter.rs"]
mod ambiguous;
#[path = "ReadGroupBlackListReadFilter.rs"]
mod blacklist;
#[path = "MateDistantReadFilter.rs"]
mod distant;
#[path = "ExcessiveEndClippedReadFilter.rs"]
mod excessive_end;
#[path = "flow/ReadGroupHasFlowOrderReadFilter.rs"]
mod flow;
#[path = "LibraryReadFilter.rs"]
mod library_name;
#[path = "MappingQualityReadFilter.rs"]
mod mapping_quality;
#[path = "MetricsReadFilter.rs"]
pub(crate) mod metrics;
#[path = "NotOpticalDuplicateReadFilter.rs"]
pub(crate) mod optical;
#[path = "OverclippedReadFilter.rs"]
mod overclipped;
#[path = "IntervalOverlapReadFilter.rs"]
mod overlap;
#[path = "PlatformReadFilter.rs"]
mod platform;
#[path = "PlatformUnitReadFilter.rs"]
mod platform_unit;
#[path = "ReadGroupReadFilter.rs"]
mod read_group_filter;
#[path = "ReadNameReadFilter.rs"]
mod read_name;
#[path = "ReadStrandFilter.rs"]
mod read_strand;
#[path = "ReadTagValueFilter.rs"]
mod read_tag;
#[path = "JexlExpressionReadTagValueFilter.rs"]
mod jexl_read_tag;
pub(crate) use jexl_read_tag::RecordExpression;
#[path = "SampleReadFilter.rs"]
mod sample;
#[path = "SoftClippedReadFilter.rs"]
mod soft_clipped;

// Barclay ClassFinder retains class discovery order from the GATK 4.7.0.0
// distribution. Required arguments use this order even if -RF is reversed.
// Keep each class's fields in declaration order. The two mapping bounds
// are already registered by the reader's common argument collection.
use crate::read_filter_argument_definitions as rf;
pub(crate) const ARGUMENTS: &[(Spec<'static>, &str)] = &[
    (
        Spec::new(rf::AMBIGUOUS_FILTER_FRACTION_NAME, "", false, false),
        "AmbiguousBaseReadFilter",
    ),
    (
        Spec::new(rf::AMBIGUOUS_FILTER_BASES_NAME, "", false, false),
        "AmbiguousBaseReadFilter",
    ),
    (
        Spec::new(rf::READ_FILTER_EXPRESSION_LONG_NAME, "", false, true),
        "JexlExpressionReadTagValueFilter",
    ),
    (
        Spec::new(rf::MATE_TOO_DISTANT_LENGTH, "", false, false),
        "MateDistantReadFilter",
    ),
    library_name::ARGUMENT,
    read_strand::ARGUMENT,
    (
        Spec::new(rf::FILTER_TOO_SHORT_NAME, "", false, false),
        "OverclippedReadFilter",
    ),
    (
        Spec::new(rf::DONT_REQUIRE_SOFT_CLIPS_BOTH_ENDS_NAME, "", true, false),
        "OverclippedReadFilter",
    ),
    (
        Spec::new(rf::MAXIMUM_END_CLIPPED_BASES, "", false, false),
        "ExcessiveEndClippedReadFilter",
    ),
    (
        Spec::new(rf::KEEP_INTERVAL_NAME, "", false, true).suppress_file_expansion(),
        "IntervalOverlapReadFilter",
    ),
    (
        Spec::new(rf::BLACK_LISTED_LANES_LONG_NAME, "", false, true),
        "PlatformUnitReadFilter",
    ),
    read_group_filter::ARGUMENT,
    (
        Spec::new(rf::READ_GROUP_BLACK_LIST_LONG_NAME, "", false, true),
        "ReadGroupBlackListReadFilter",
    ),
    (
        Spec::new(rf::SOFT_CLIPPED_RATIO_THRESHOLD, "", false, false),
        "SoftClippedReadFilter",
    ),
    (
        Spec::new(rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD, "", false, false),
        "SoftClippedReadFilter",
    ),
    (
        Spec::new(rf::MAX_FRAGMENT_LENGTH_NAME, "", false, false),
        "FragmentLengthReadFilter",
    ),
    (
        Spec::new(rf::MIN_FRAGMENT_LENGTH_NAME, "", false, false),
        "FragmentLengthReadFilter",
    ),
    read_name::ARGUMENT,
    sample::ARGUMENT,
    (
        Spec::new(rf::READ_FILTER_TAG, "", false, false),
        "ReadTagValueFilter",
    ),
    (
        Spec::new(rf::READ_FILTER_TAG_COMP, "", false, false),
        "ReadTagValueFilter",
    ),
    (
        Spec::new(rf::READ_FILTER_TAG_OP, "", false, false),
        "ReadTagValueFilter",
    ),
    (
        Spec::new(rf::MAX_READ_LENGTH_ARG_NAME, "", false, false),
        "ReadLengthReadFilter",
    ),
    (
        Spec::new(rf::MIN_READ_LENGTH_ARG_NAME, "", false, false),
        "ReadLengthReadFilter",
    ),
    (
        Spec::new(rf::PL_FILTER_NAME_LONG_NAME, "", false, true),
        "PlatformReadFilter",
    ),
    (
        Spec::new("read-filter-max-hmer", "", false, false),
        "FlowBasedTPAttributeValidReadFilter",
    ),
];

pub(crate) fn validate(args: &ParsedArguments<'_>, mapping_quality_default: bool) -> HtsResult<()> {
    validate_defaults(args, mapping_quality_default, false)
}

/// Bind the conditional fields even for walkers that never iterate a
/// ReadsContext. No predicate is evaluated, so a cleared boxed number must
/// not be unboxed. A primitive or required collection still rejects null.
pub(crate) fn bind_header_arguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    for (key, value) in args.occurrences() {
        if value == Some("null") {
            reject_required_clear(key, &[])?;
        }
        let _ = bind_filter_number(args, key, value)?;
    }
    if args.has(rf::READ_FILTER_TAG_COMP) || args.has(rf::READ_FILTER_TAG_OP) {
        read_tag::native::ReadTagValueFilter::validate_operands(
            args.get(rf::READ_FILTER_TAG_COMP), args.get(rf::READ_FILTER_TAG_OP),
        )?;
    }
    validate(args, false)
}

/// Barclay keeps the prior group only for an explicit, untagged clear.
/// A literal "null" from a list is data, and a later value cannot repair
/// an explicit clear of a required collection.
pub(crate) fn bind_filter_collection(args: &ParsedArguments<'_>, key: &str) -> HtsResult<()> {
    let Some((prior, _)) = args.clearedGroups(key).next() else {
        return Ok(());
    };
    // An empty expansion file still counts as a prior operand.
    let warn = !prior.is_empty()
        || args.originalCommandLineValues(key).next().is_some_and(|first| first != "null");
    reject_required_clear(key, if warn { &args.warnings } else { &[] })
}

#[cold]
fn reject_required_clear(key: &str, warnings: &[String]) -> HtsResult<()> {
    if let Some((spec, _)) = ARGUMENTS.iter().find(|(s, _)| s.collection && s.name == key) {
        let display = if spec.short.is_empty() { key.to_owned() }
            else { format!("{}/{key}", spec.short) };
        if !warnings.is_empty() {
            let suffix = format!(": {display}.");
            if let Some(warning) = warnings.iter().find(|s| s.ends_with(&suffix)) {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
        }
        return Err(Failure(1, format!(r#"Non "null" value must be provided for '{display}'"#)));
    }
    Ok(())
}

fn bind_filter_number(
    args: &ParsedArguments<'_>, key: &str, value: Option<&str>,
) -> HtsResult<Option<i32>> {
    use crate::flow_based_argument_collection_native::{doubleArg, integerArg};
    match key {
        rf::MINIMUM_MAPPING_QUALITY_NAME | rf::MAXIMUM_END_CLIPPED_BASES |
        rf::MATE_TOO_DISTANT_LENGTH | rf::FILTER_TOO_SHORT_NAME |
        rf::MIN_FRAGMENT_LENGTH_NAME | rf::MAX_FRAGMENT_LENGTH_NAME |
        rf::MIN_READ_LENGTH_ARG_NAME | "read-filter-max-hmer" => {
            return integerArg(args, key, 0).map(Some);
        }
        rf::AMBIGUOUS_FILTER_BASES_NAME | rf::MAXIMUM_MAPPING_QUALITY_NAME |
        rf::MAX_READ_LENGTH_ARG_NAME if value != Some("null") => {
            return integerArg(args, key, 0).map(Some);
        }
        rf::AMBIGUOUS_FILTER_FRACTION_NAME => { doubleArg(args, key, 0.0)?; }
        rf::SOFT_CLIPPED_RATIO_THRESHOLD | rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD
            if value != Some("null") => { doubleArg(args, key, 0.0)?; }
        _ => {}
    }
    Ok(None)
}

/// Decode one scalar where Barclay binds its descriptor. A missing or
/// cleared boxed integer has no value. Keep the parsed mapping bounds
/// available to the ordinary readers without constructing a predicate.
pub(crate) fn bind_filter_scalar(
    args: &ParsedArguments<'_>, key: &str,
) -> HtsResult<Option<i32>> {
    let Some(value) = args.get(key) else { return Ok(None) };
    match key {
        rf::READ_FILTER_TAG_COMP => {
            read_tag::native::ReadTagValueFilter::validate_operands(Some(value), None)?;
        }
        rf::READ_FILTER_TAG_OP => {
            read_tag::native::ReadTagValueFilter::validate_operands(None, Some(value))?;
        }
        _ => return bind_filter_number(args, key, Some(value)),
    }
    Ok(None)
}

/// Bind filter-only descriptors in the same order as ReadWalker. The upper
/// bound is boxed, the lower is primitive. Preserve the converted bounds
/// until the caller actually constructs the predicates.
pub(crate) fn bind_plugin_fields(
    args: &ParsedArguments<'_>, default_minimum: i32,
) -> HtsResult<(i32, i32)> {
    let field = |name| bind_filter_scalar(args, name);
    let collection = |name| bind_filter_collection(args, name);
    let _ = field(rf::MIN_FRAGMENT_LENGTH_NAME)?;
    let _ = field(rf::MIN_READ_LENGTH_ARG_NAME)?;
    let _ = field(rf::MAX_FRAGMENT_LENGTH_NAME)?;
    let _ = field(rf::READ_FILTER_TAG_COMP)?;
    let _ = field(rf::MATE_TOO_DISTANT_LENGTH)?;
    let _ = field(rf::AMBIGUOUS_FILTER_BASES_NAME)?;
    let _ = field(rf::MAXIMUM_END_CLIPPED_BASES)?;
    collection(rf::LIBRARY_NAME)?;
    let _ = field(rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD)?;
    let max = field(rf::MAXIMUM_MAPPING_QUALITY_NAME)?.unwrap_or(i32::MAX);
    collection(rf::PL_FILTER_NAME_LONG_NAME)?;
    let _ = field(rf::SOFT_CLIPPED_RATIO_THRESHOLD)?;
    let _ = field(rf::AMBIGUOUS_FILTER_FRACTION_NAME)?;
    collection(rf::KEEP_INTERVAL_NAME)?;
    collection(rf::READ_FILTER_EXPRESSION_LONG_NAME)?;
    collection(rf::READ_NAME_LONG_NAME)?;
    let _ = field("read-filter-max-hmer")?;
    let _ = field(rf::MAX_READ_LENGTH_ARG_NAME)?;
    let _ = field(rf::FILTER_TOO_SHORT_NAME)?;
    collection(rf::READ_GROUP_BLACK_LIST_LONG_NAME)?;
    let _ = field(rf::READ_FILTER_TAG_OP)?;
    let min = field(rf::MINIMUM_MAPPING_QUALITY_NAME)?.unwrap_or(default_minimum);
    collection(rf::SAMPLE_NAME)?;
    collection(rf::BLACK_LISTED_LANES_LONG_NAME)?;
    Ok((min, max))
}

pub(crate) fn has_header_arguments(args: &ParsedArguments<'_>) -> bool {
    [
        rf::READ_FILTER_LONG_NAME, rf::INVERTED_READ_FILTER_LONG_NAME,
        rf::DISABLE_READ_FILTER_LONG_NAME, rf::DISABLE_TOOL_DEFAULT_READ_FILTERS,
        rf::MINIMUM_MAPPING_QUALITY_NAME, rf::MAXIMUM_MAPPING_QUALITY_NAME,
    ].iter().any(|key| args.has(key)) || ARGUMENTS.iter().any(|(spec, _)| args.has(spec.name))
}

pub(crate) fn validate_bound_header_arguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    validate_owners(args, false, false)
}

/// Resolve the descriptor before checking required command options.
pub(crate) fn resolve_header_plugins(args: &ParsedArguments<'_>) -> HtsResult<()> {
    bind_plugin_fields(args, 10)?;
    validate_bound_header_arguments(args)?;
    super::filter_options::native::validateWalkerPlugins(args, &["WellformedReadFilter"], true)
}

/// NamedArgumentDefinition.validateValues checks conflicts and missing
/// operands together, after plugin resolution and the tool's own arguments.
/// A cleared scalar counts as supplied, an empty collection does not.
pub(crate) fn check_header_arguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let enabled = args.getUserEnabledReadFilterNames();
    let inverted = args.getUserEnabledInvertedReadFilterNames();
    if enabled.is_empty() && inverted.is_empty() {
        return Ok(());
    }
    for (spec, owner) in ARGUMENTS {
        check_mutex(args, spec.name)?;
        let required = spec.collection || matches!(spec.name,
            rf::MAX_READ_LENGTH_ARG_NAME | rf::KEEP_READ_GROUP_LONG_NAME |
            rf::KEEP_REVERSE_STRAND_ONLY_NAME | rf::READ_FILTER_TAG
        );
        if required && enabled.iter().chain(inverted).any(|name| name.as_str() == *owner)
            && args.values(spec.name).is_empty()
        {
            return Err(Failure(1, format!(
                "Argument {} was missing: Argument '{}' is required", spec.name, spec.name
            )));
        }
    }
    Ok(())
}

/// Only this delegate parses user-supplied text during setHeader. Negating
/// a filter sets the wrapper's header, not the delegate's.
pub(crate) fn initialize_header_arguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    if args.getUserEnabledReadFilterNames().iter().any(|name| name == "ReadGroupBlackListReadFilter") {
        blacklist::parseReadGroupFilters(args.values(rf::READ_GROUP_BLACK_LIST_LONG_NAME))?;
    }
    Ok(())
}

pub(crate) fn validate_defaults(args: &ParsedArguments<'_>, mapping_quality_default: bool,
                               read_length_default: bool) -> HtsResult<()> {
    validate_owners(args, mapping_quality_default, read_length_default)?;
    check_mutex(args, rf::AMBIGUOUS_FILTER_FRACTION_NAME)?;
    check_mutex(args, rf::SOFT_CLIPPED_RATIO_THRESHOLD)
}

/// Barclay rejects a dependent argument with no owning plugin before
/// resolving the plugin names and trimming the list of active arguments.
pub(crate) fn validate_owners(
    args: &ParsedArguments<'_>, mapping_quality_default: bool, read_length_default: bool,
) -> HtsResult<()> {
    let selected = |owner: &str| {
        (read_length_default && owner == "ReadLengthReadFilter") || args.getAllUserEnabledReadFilterNames()
            .any(|name| name == owner)
    };
    let check = |key: &str, short: &str, owner: &str| {
        if args.has(key) && !selected(owner) {
            return Err(Failure(1, format!(
                "Argument \"{short}/{key}\" is only valid when the argument \"{owner}\" is specified"
            )));
        }
        Ok(())
    };
    for (spec, owner) in ARGUMENTS {
        check(spec.name, spec.short, owner)?;
        // MappingQualityReadFilter follows ReadStrandFilter in the JAR.
        // Its two bounds are registered separately for tools with defaults.
        if !mapping_quality_default && spec.name == rf::KEEP_REVERSE_STRAND_ONLY_NAME {
            check(rf::MINIMUM_MAPPING_QUALITY_NAME, "", "MappingQualityReadFilter")?;
            check(rf::MAXIMUM_MAPPING_QUALITY_NAME, "", "MappingQualityReadFilter")?;
        }
    }
    Ok(())
}

fn check_mutex(args: &ParsedArguments<'_>, first: &str) -> HtsResult<()> {
    let second = match first {
        rf::AMBIGUOUS_FILTER_FRACTION_NAME => rf::AMBIGUOUS_FILTER_BASES_NAME,
        rf::SOFT_CLIPPED_RATIO_THRESHOLD => rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD,
        _ => return Ok(()),
    };
    if args.has(first) && args.has(second) {
        return Err(Failure(
            1,
            format!("Argument '{first}' cannot be used in conjunction with argument(s) {second}"),
        ));
    }
    Ok(())
}

fn decimal(args: &ParsedArguments<'_>, name: &str) -> HtsResult<Option<f64>> {
    args.get(name).map(|raw| double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))).transpose()
}

pub(crate) fn read_group(read: &SAMRecord) -> HtsResult<Option<&str>> {
    match read.pending_group_and_program() {
        Some((group, _)) => Ok(group),
        None => read.getStringAttribute(SAMTag::RG).map_err(bad_record),
    }
}

fn read_group_record(read: &SAMRecord, inverted: bool) -> HtsResult<Option<&SAMReadGroupRecord>> {
    // ReadFilterNegate.setHeader sets the wrapper's header, not
    // its delegate's. ReadUtils.getSAMReadGroupRecord dereferences
    // that null header only for reads with a non-null RG tag.
    let Some(id) = read_group(read)? else {
        return Ok(None);
    };
    let header = read.getHeader().filter(|_| !inverted).ok_or_else(|| bad_record(
        "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getReadGroup(String)\" because \"header\" is null"
    ))?;
    Ok(header.getReadGroup(id))
}

// SAMRecordToGATKReadAdapter.mateIsUnmapped is only valid for paired reads.
pub(crate) fn mate_unmapped(read: &SAMRecord) -> bool {
    read.getFlags() & 0x8 != 0
        || read.getMateReferenceName() == "*"
        || read.getMateAlignmentStart() == 0
}

// NonChimericOriginalAlignmentReadFilter only reads OA's first component
// when both AddOriginalAlignmentTags fields are present.
fn non_chimeric_original_alignment(read: &SAMRecord) -> HtsResult<bool> {
    use crate::add_original_alignment_tags_native::{getOAContig, MATE_CONTIG_TAG_NAME, OA_TAG_NAME};
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;
    let Some(oa) = read.getAttribute(OA_TAG_NAME).map_err(bad_record)? else {
        return Ok(true);
    };
    let Some(mate) = read.getAttribute(MATE_CONTIG_TAG_NAME).map_err(bad_record)? else {
        return Ok(true);
    };
    if let (SAMTagValue::String(oa), SAMTagValue::String(mate)) = (oa, mate) {
        return Ok(getOAContig(oa.as_bytes()).map_err(bad_record)? == mate.as_bytes());
    }
    let as_string = |v: &SAMTagValue| -> HtsResult<JStr> {
        match v {
            SAMTagValue::String(s) => Ok(JStr::from(s.as_str())),
            SAMTagValue::Character(c) => Ok(JStr::from_slice(&[*c])),
            SAMTagValue::ByteArray(bytes) => {
                let bytes = bytes.toVec();
                let s =
                    std::str::from_utf8(&bytes).map_err(|_| unsupported("invalid UTF-8 OA/XM"))?;
                Ok(JStr::from(s))
            }
            v => v
                .asInteger()
                .map(|n| JStr::default().plus(&n))
                .ok_or_else(|| unsupported("floating or array OA/XM")),
        }
    };
    let oa = as_string(oa)?;
    let contig = getOAContig(oa.as_units()).map_err(bad_record)?;
    Ok(contig == as_string(mate)?.as_units())
}

// CigarUtils.isGood uses HTSJDK validation before the extra indel checks.
fn good_cigar(read: &SAMRecord) -> HtsResult<bool> {
    let cigar = read.getCigar().map_err(bad_record)?;
    if cigar.isValid(None, -1).is_some() {
        return Ok(false);
    }
    let elements = cigar.getCigarElements();
    if elements
        .windows(2)
        .any(|pair| pair[0].getOperator().isIndel() && pair[1].getOperator().isIndel())
    {
        return Ok(false);
    }
    let mut unclipped = elements
        .iter()
        .map(|e| e.getOperator())
        .filter(|op| !op.isClipping());
    Ok(unclipped.next() != Some(CigarOperator::D)
        && unclipped.next_back() != Some(CigarOperator::D))
}

pub(crate) enum Filter<'a> {
    Wellformed,
    AllowAll,
    Mapped,
    NotDuplicate,
    PassesVendorQualityCheck,
    PrimaryLine,
    NotSecondaryAlignment,
    NotSupplementaryAlignment,
    Paired,
    ProperlyPaired,
    NotProperlyPaired,
    FirstOfPair,
    SecondOfPair,
    HasReadGroup,
    MappingQualityAvailable,
    MappingQualityNotZero,
    MappingQuality(i32, i32),
    ReadLength(ReadLengthReadFilter),
    FragmentLength(FragmentLengthReadFilter),
    ReadStrand(bool),
    ReadName(HashSet<&'a str>),
    ReadGroup(Option<&'a str>),
    Sample(HashSet<&'a str>),
    Library(HashSet<&'a str>),
    CigarContainsNoN,
    GoodCigar,
    NonZeroFragmentLength,
    MatchingBasesAndQuals,
    MateOnSameContigOrNoMappedMate,
    MateDifferentStrand,
    NonZeroReferenceLengthAlignment,
    ReadLengthEqualsCigarLength,
    SeqIsStored,
    ValidAlignmentStart,
    ValidAlignmentEnd,
    MateUnmappedAndUnmapped,
    AlignmentAgreesWithHeader,
    MateDistant(i32),
    ExcessiveEndClipped(i32),
    Overclipped(i32, bool),
    AmbiguousBase(f64, Option<i32>),
    SoftClipped(Option<f64>, bool),
    ReadTagValue(read_tag::native::ReadTagValueFilter<'a>),
    JexlReadTag(jexl_read_tag::JexlExpressionReadTagValueFilter<'a>),
    Platform(platform::native::PlatformReadFilter),
    PlatformUnit(HashSet<&'a str>),
    ReadGroupBlackList(&'a [String], Vec<(String, String)>),
    ReadGroupHasFlowOrder(bool),
    IntervalOverlap(overlap::native::IntervalOverlapReadFilter<'a>),
    Metrics(metrics::MetricsReadFilter),
    NotOpticalDuplicate,
    NonChimericOriginalAlignment,
    HmerQualitySymetric,
    FlowBasedTPAttributeSymetric,
    FlowBasedTPAttributeValid(super::tp_valid::FlowBasedTPAttributeValidReadFilter),
    WellformedFlowBased(bool),
    InsertSizeDefaults(i32, i32),
}

impl<'a> Filter<'a> {
    // Collapse only the exact, non-inverted insert-size chain. Custom
    // filters retain their order, header initialization and diagnostics.
    pub(crate) fn combineInsertSizeFilters(filters: &mut Vec<(Self, bool)>) {
        if let [
            (Self::Wellformed, false),
            (Self::Mapped, false),
            (Self::Paired, false),
            (Self::NonZeroFragmentLength, false),
            (Self::FirstOfPair, false),
            (Self::ProperlyPaired, false),
            (Self::NotDuplicate, false),
            (Self::NotSecondaryAlignment, false),
            (Self::NotSupplementaryAlignment, false),
            (Self::MappingQuality(min, max), false),
        ] = filters.as_slice()
        {
            let combined = Self::InsertSizeDefaults(*min, *max);
            filters.clear();
            filters.push((combined, false));
        }
    }

    pub(crate) fn parse(
        name: &str,
        args: &'a ParsedArguments<'_>,
        min: i32,
        max: i32,
    ) -> HtsResult<Self> {
        let required = |key: &str| {
            args.get(key).ok_or_else(|| {
                Failure(
                    1,
                    format!("Argument {key} was missing: Argument '{key}' is required"),
                )
            })
        };
        let values = |key: &str| -> HtsResult<HashSet<&'a str>> {
            required(key)?;
            Ok(args.values(key).iter().map(String::as_str).collect())
        };
        Ok(match name {
            "WellformedReadFilter" => Self::Wellformed,
            "AllowAllReadsReadFilter" => Self::AllowAll,
            "MappedReadFilter" => Self::Mapped,
            "NotDuplicateReadFilter" => Self::NotDuplicate,
            "MetricsReadFilter" => Self::Metrics(metrics::MetricsReadFilter::default()),
            "NotOpticalDuplicateReadFilter" => Self::NotOpticalDuplicate,
            "NonChimericOriginalAlignmentReadFilter" => Self::NonChimericOriginalAlignment,
            "HmerQualitySymetricReadFilter" => Self::HmerQualitySymetric,
            "FlowBasedTPAttributeSymetricReadFilter" => Self::FlowBasedTPAttributeSymetric,
            "FlowBasedTPAttributeValidReadFilter" => Self::FlowBasedTPAttributeValid(
                super::tp_valid::FlowBasedTPAttributeValidReadFilter(number(
                    args,
                    "read-filter-max-hmer",
                    12,
                )?),
            ),
            "WellformedFlowBasedReadFilter" => Self::WellformedFlowBased(
                args.get("verbosity") != Some("ERROR"),
            ),
            "PassesVendorQualityCheckReadFilter" => Self::PassesVendorQualityCheck,
            "PrimaryLineReadFilter" => Self::PrimaryLine,
            "NotSecondaryAlignmentReadFilter" => Self::NotSecondaryAlignment,
            "NotSupplementaryAlignmentReadFilter" => Self::NotSupplementaryAlignment,
            "PairedReadFilter" => Self::Paired,
            "ProperlyPairedReadFilter" => Self::ProperlyPaired,
            "NotProperlyPairedReadFilter" => Self::NotProperlyPaired,
            "FirstOfPairReadFilter" => Self::FirstOfPair,
            "SecondOfPairReadFilter" => Self::SecondOfPair,
            "HasReadGroupReadFilter" => Self::HasReadGroup,
            "MappingQualityAvailableReadFilter" => Self::MappingQualityAvailable,
            "MappingQualityNotZeroReadFilter" => Self::MappingQualityNotZero,
            "MappingQualityReadFilter" => Self::MappingQuality(min, max),
            "ReadLengthReadFilter" => {
                required("max-read-length")?;
                Self::ReadLength(ReadLengthReadFilter {
                    minimum: number(args, "min-read-length", 1)?,
                    maximum: number(args, "max-read-length", i32::MAX)?,
                })
            }
            "FragmentLengthReadFilter" => Self::FragmentLength(FragmentLengthReadFilter {
                minimum: number(args, "min-fragment-length", 0)?,
                maximum: number(args, "max-fragment-length", 1_000_000)?,
            }),
            "ReadStrandFilter" => Self::ReadStrand(required(rf::KEEP_REVERSE_STRAND_ONLY_NAME)? == "true"),
            "ReadNameReadFilter" => Self::ReadName(values(rf::READ_NAME_LONG_NAME)?),
            "ReadGroupReadFilter" => Self::ReadGroup(Some(required(rf::KEEP_READ_GROUP_LONG_NAME)?).filter(|&v| v != "null")),
            "SampleReadFilter" => Self::Sample(values(rf::SAMPLE_NAME)?),
            "LibraryReadFilter" => Self::Library(values(rf::LIBRARY_NAME)?),
            "CigarContainsNoNOperator" => Self::CigarContainsNoN,
            "GoodCigarReadFilter" => Self::GoodCigar,
            "NonZeroFragmentLengthReadFilter" => Self::NonZeroFragmentLength,
            "MatchingBasesAndQualsReadFilter" => Self::MatchingBasesAndQuals,
            "MateOnSameContigOrNoMappedMateReadFilter" => Self::MateOnSameContigOrNoMappedMate,
            "MateDifferentStrandReadFilter" => Self::MateDifferentStrand,
            "NonZeroReferenceLengthAlignmentReadFilter" => Self::NonZeroReferenceLengthAlignment,
            "ReadLengthEqualsCigarLengthReadFilter" => Self::ReadLengthEqualsCigarLength,
            "SeqIsStoredReadFilter" => Self::SeqIsStored,
            "ValidAlignmentStartReadFilter" => Self::ValidAlignmentStart,
            "ValidAlignmentEndReadFilter" => Self::ValidAlignmentEnd,
            "MateUnmappedAndUnmappedReadFilter" => Self::MateUnmappedAndUnmapped,
            "AlignmentAgreesWithHeaderReadFilter" => Self::AlignmentAgreesWithHeader,
            "MateDistantReadFilter" => {
                Self::MateDistant(number(args, "mate-too-distant-length", 1000)?)
            }
            "ExcessiveEndClippedReadFilter" => {
                Self::ExcessiveEndClipped(number(args, "max-clipped-bases", 1000)?)
            }
            "OverclippedReadFilter" => Self::Overclipped(
                number(args, "filter-too-short", 30)?,
                args.get("dont-require-soft-clips-both-ends") == Some("true"),
            ),
            "AmbiguousBaseReadFilter" => Self::AmbiguousBase(
                decimal(args, "ambig-filter-frac")?.unwrap_or(0.05),
                args.get("ambig-filter-bases")
                    .map(|_| number(args, "ambig-filter-bases", 0))
                    .transpose()?,
            ),
            "SoftClippedReadFilter" => {
                let ends = args.has("max-soft-clipped-leading-trailing-ratio");
                let key = if ends {
                    "max-soft-clipped-leading-trailing-ratio"
                } else {
                    "max-soft-clipped-ratio"
                };
                Self::SoftClipped(decimal(args, key)?, ends)
            }
            "JexlExpressionReadTagValueFilter" => {
                required(rf::READ_FILTER_EXPRESSION_LONG_NAME)?;
                Self::JexlReadTag(jexl_read_tag::JexlExpressionReadTagValueFilter::new(
                    args.values(rf::READ_FILTER_EXPRESSION_LONG_NAME),
                ))
            }
            "ReadTagValueFilter" => Self::ReadTagValue(read_tag::native::ReadTagValueFilter::new(
                required("read-filter-tag")?,
                args.get("read-filter-tag-comp"),
                args.get("read-filter-tag-op"),
            )?),
            "PlatformReadFilter" => {
                required("platform-filter-name")?;
                Self::Platform(platform::native::PlatformReadFilter::new(
                    args.values("platform-filter-name"),
                ))
            }
            "PlatformUnitReadFilter" => Self::PlatformUnit(values("black-listed-lanes")?),
            "ReadGroupBlackListReadFilter" => {
                required("read-group-black-list")?;
                Self::ReadGroupBlackList(args.values("read-group-black-list"), Vec::new())
            }
            "ReadGroupHasFlowOrderReadFilter" => Self::ReadGroupHasFlowOrder(
                args.get("verbosity") != Some("ERROR"),
            ),
            "IntervalOverlapReadFilter" => {
                required("keep-intervals")?;
                Self::IntervalOverlap(overlap::native::IntervalOverlapReadFilter::new(
                    args.values("keep-intervals"),
                    args.get("verbosity") != Some("ERROR"),
                ))
            }
            _ => return Err(unsupported(name)),
        })
    }

    pub(crate) fn set_header(&mut self, inverted: bool) -> HtsResult<()> {
        // ReadFilterNegate does not propagate setHeader to its delegate.
        if !inverted {
            if let Self::ReadGroupBlackList(raw, terms) = self {
                *terms = blacklist::parseReadGroupFilters(raw)?;
            }
        }
        Ok(())
    }

    pub(crate) fn test(
        &self,
        read: &SAMRecord,
        dictionary: &SAMSequenceDictionary,
        inverted: bool,
    ) -> HtsResult<bool> {
        let flags = read.getFlags();
        Ok(match self {
            Self::Wellformed if inverted => {
                // ReadFilterNegate.setHeader does not initialize its delegate.
                // The failure only occurs if a read reaches this predicate.
                return Err(bad_record(r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.filters.ReadFilter.test(org.broadinstitute.hellbender.utils.read.GATKRead)" because "this.wellFormedFilter" is null"#));
            }
            Self::Wellformed => return wellformed::test(read, dictionary),
            Self::InsertSizeDefaults(min, max) => {
                // Evaluate the fallible predicate first, even on reads
                // rejected by a later flag. FirstOfPair (0x41) and
                // ProperlyPaired (0x03) both require the paired bit.
                wellformed::test(read, dictionary)?
                    && wellformed::mapped(read)
                    && flags & 0x43 == 0x43
                    && read.getInferredInsertSize() != 0
                    && !read.getDuplicateReadFlag()
                    && !read.isSecondaryOrSupplementary()
                    && mapping_quality::test(read, *min, *max)
            }
            Self::AllowAll => true,
            Self::Mapped => wellformed::mapped(read),
            Self::NotDuplicate => !read.getDuplicateReadFlag(),
            Self::Metrics(filter) => filter.test_native(read),
            Self::NotOpticalDuplicate => return optical::test_native(read),
            Self::NonChimericOriginalAlignment => return non_chimeric_original_alignment(read),
            Self::HmerQualitySymetric => {
                return super::hmer_quality::HmerQualitySymetricReadFilter.test_native(read)
            }
            Self::FlowBasedTPAttributeSymetric => {
                return super::tp_symmetric::FlowBasedTPAttributeSymetricReadFilter
                    .test_native(read)
            }
            Self::FlowBasedTPAttributeValid(filter) => return filter.test_native(read),
            Self::WellformedFlowBased(warn) => {
                if inverted {
                    return Err(bad_record(concat!(
                        "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.filters.ReadFilter.test(",
                        "org.broadinstitute.hellbender.utils.read.GATKRead)\" because \"this.wellFormedFilter\" is null"
                    )));
                }
                return super::wellformed_flow::test_native(read, || {
                    Ok(wellformed::test(read, dictionary)?
                        && flow::test_native(read_group_record(read, false)?, *warn))
                });
            }
            Self::PassesVendorQualityCheck => !read.getReadFailsVendorQualityCheckFlag(),
            Self::PrimaryLine => !read.isSecondaryOrSupplementary(),
            Self::NotSecondaryAlignment => !read.isSecondaryAlignment(),
            Self::NotSupplementaryAlignment => !read.getSupplementaryAlignmentFlag(),
            Self::Paired => read.getReadPairedFlag(),
            Self::ProperlyPaired => flags & 0x3 == 0x3,
            Self::NotProperlyPaired => flags & 0x3 == 0x1,
            Self::FirstOfPair => flags & 0x41 == 0x41,
            Self::SecondOfPair => flags & 0x81 == 0x81,
            Self::HasReadGroup => return wellformed::has_read_group(read),
            Self::MappingQualityAvailable => read.getMappingQuality() != 255,
            Self::MappingQualityNotZero => read.getMappingQuality() != 0,
            Self::MappingQuality(min, max) => mapping_quality::test(read, *min, *max),
            Self::ReadLength(filter) => filter.test(getLength(read)?),
            Self::FragmentLength(filter) => {
                filter.test(read.getReadPairedFlag(), read.getInferredInsertSize())
            }
            Self::ReadStrand(reverse) => read_strand::test(read, *reverse),
            Self::MateDistant(distance) => {
                read.getReadPairedFlag()
                    && wellformed::mapped(read)
                    && !mate_unmapped(read)
                    && distant::test(read, *distance)
            }
            Self::ExcessiveEndClipped(maximum) => {
                excessive_end::test(read.getCigar().map_err(bad_record)?, *maximum)
            }
            Self::Overclipped(minimum, single) => {
                overclipped::test(read.getCigar().map_err(bad_record)?, *minimum, *single)
            }
            Self::AmbiguousBase(fraction, maximum) => {
                let bases = read
                    .tryGetReadBases()
                    .map_err(bad_record)?
                    .unwrap_or_default();
                ambiguous::test(bases, *fraction, *maximum)
            }
            Self::SoftClipped(maximum, ends) => {
                // The original throws on the first evaluated read only.
                let maximum = maximum.ok_or_else(|| {
                    Failure(
                        2,
                        concat!(
                            "Must provide one of the following arguments: ",
                            "max-soft-clipped-ratio,max-soft-clipped-leading-trailing-ratio"
                        )
                        .into(),
                    )
                })?;
                soft_clipped::test(read.getCigar().map_err(bad_record)?, maximum, *ends)
            }
            Self::CigarContainsNoN => !read
                .getCigar()
                .map_err(bad_record)?
                .containsOperator(CigarOperator::N),
            Self::GoodCigar => return good_cigar(read),
            Self::NonZeroFragmentLength => read.getInferredInsertSize() != 0,
            Self::MatchingBasesAndQuals => {
                let (bases, qualities) = super::adapter::getLengthAndQualityCount(read)?;
                bases == qualities
            }
            Self::MateOnSameContigOrNoMappedMate => {
                !read.getReadPairedFlag()
                    || mate_unmapped(read)
                    || (wellformed::mapped(read)
                        && read.getReferenceName() == read.getMateReferenceName())
            }
            Self::MateDifferentStrand => {
                read.getReadPairedFlag()
                    && wellformed::mapped(read)
                    && !mate_unmapped(read)
                    && (flags & 0x20 != 0) != read.getReadNegativeStrandFlag()
            }
            Self::NonZeroReferenceLengthAlignment => read
                .getCigar()
                .map_err(bad_record)?
                .getCigarElements()
                .iter()
                .any(|e| e.getOperator().consumesReferenceBases() && e.getLength() > 0),
            Self::ReadLengthEqualsCigarLength => {
                !wellformed::mapped(read)
                    || getLength(read)? == read.getCigar().map_err(bad_record)?.getReadLength()
            }
            Self::SeqIsStored => getLength(read)? > 0,
            Self::ValidAlignmentStart => !wellformed::mapped(read) || read.getAlignmentStart() > 0,
            Self::ValidAlignmentEnd => {
                !wellformed::mapped(read)
                    || read
                        .getAlignmentEnd()
                        .map_err(bad_record)?
                        .wrapping_sub(read.getAlignmentStart())
                        .wrapping_add(1)
                        >= 0
            }
            Self::MateUnmappedAndUnmapped => {
                wellformed::mapped(read) && !(read.getReadPairedFlag() && mate_unmapped(read))
            }
            Self::AlignmentAgreesWithHeader => alignment_agrees::test(read, dictionary, inverted)?,
            Self::ReadName(names) => read_name::test(read, names)?,
            Self::ReadGroup(group) => read_group_filter::test(read, *group)?,
            Self::Sample(names) => sample::test(read, inverted, names)?,
            Self::Library(names) => library_name::test(read, inverted, names)?,
            Self::ReadTagValue(filter) => filter.test(read)?,
            Self::JexlReadTag(filter) => filter.test(read)?,
            Self::IntervalOverlap(filter) => return filter.test(read, dictionary, inverted),
            Self::ReadGroupBlackList(_, terms) => {
                blacklist::test_native(read_group_record(read, inverted)?, terms)
            }
            Self::ReadGroupHasFlowOrder(warn) => {
                if inverted && read_group(read)?.is_some() {
                    return Err(bad_record(
                        "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getReadGroup(String)\" because \"this.samHeader\" is null"
                    ));
                }
                flow::test_native(read_group_record(read, inverted)?, *warn)
            }
            Self::Platform(filter) => {
                filter.test(read_group_record(read, inverted)?.and_then(|rg| rg.getPlatform()))
            }
            Self::PlatformUnit(lanes) => platform_unit::test(read, lanes, || {
                Ok(read_group_record(read, inverted)?.and_then(|rg| rg.getPlatformUnit()))
            })?,
        })
    }
}
