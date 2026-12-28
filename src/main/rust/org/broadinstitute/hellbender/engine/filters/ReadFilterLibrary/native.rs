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

#[path = "../AmbiguousBaseReadFilter.rs"]
mod ambiguous;
#[path = "../ReadGroupBlackListReadFilter.rs"]
mod blacklist;
#[path = "../MateDistantReadFilter.rs"]
mod distant;
#[path = "../ExcessiveEndClippedReadFilter.rs"]
mod excessive_end;
#[path = "../flow/ReadGroupHasFlowOrderReadFilter.rs"]
mod flow;
#[path = "../MetricsReadFilter.rs"]
pub(crate) mod metrics;
#[path = "../NotOpticalDuplicateReadFilter.rs"]
pub(crate) mod optical;
#[path = "../OverclippedReadFilter.rs"]
mod overclipped;
#[path = "../IntervalOverlapReadFilter.rs"]
mod overlap;
#[path = "../PlatformReadFilter.rs"]
mod platform;
#[path = "../PlatformUnitReadFilter.rs"]
mod platform_unit;
#[path = "../ReadTagValueFilter.rs"]
mod read_tag;
#[path = "../SoftClippedReadFilter.rs"]
mod soft_clipped;

// Pinned JAR discovery order, followed by declaration order within each
// filter. These fields are required only when their plugin is active.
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
    (
        Spec::new(rf::LIBRARY_NAME, rf::LIBRARY_NAME, false, true),
        "LibraryReadFilter",
    ),
    (
        Spec::new(rf::KEEP_REVERSE_STRAND_ONLY_NAME, "", true, false),
        "ReadStrandFilter",
    ),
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
    (
        Spec::new(rf::KEEP_READ_GROUP_LONG_NAME, "", false, false),
        "ReadGroupReadFilter",
    ),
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
    (
        Spec::new(rf::READ_NAME_LONG_NAME, "", false, true),
        "ReadNameReadFilter",
    ),
    (
        Spec::new(rf::SAMPLE_NAME, rf::SAMPLE_NAME, false, true),
        "SampleReadFilter",
    ),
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

const INTEGER_ARGUMENTS: [&str; 9] = [
    rf::AMBIGUOUS_FILTER_BASES_NAME,
    rf::MATE_TOO_DISTANT_LENGTH,
    rf::FILTER_TOO_SHORT_NAME,
    rf::MAXIMUM_END_CLIPPED_BASES,
    rf::MAX_FRAGMENT_LENGTH_NAME,
    rf::MIN_FRAGMENT_LENGTH_NAME,
    rf::MAX_READ_LENGTH_ARG_NAME,
    rf::MIN_READ_LENGTH_ARG_NAME,
    "read-filter-max-hmer",
];

#[derive(Default)]
pub(super) struct BoundValues {
    numbers: [Option<i32>; INTEGER_ARGUMENTS.len()],
    ambiguous_fraction: Option<f64>,
    clipped_ratio: Option<f64>,
    leading_trailing_ratio: Option<f64>,
    tag: read_tag::native::Arguments,
}

impl BoundValues {
    pub(super) fn bind_numbers(
        &mut self, number: impl Fn(&str) -> HtsResult<Option<i32>>,
    ) -> HtsResult<()> {
        for (value, key) in self.numbers.iter_mut().zip(INTEGER_ARGUMENTS) {
            *value = number(key)?;
        }
        Ok(())
    }

    fn number(&self, key: &str) -> Option<Option<i32>> {
        INTEGER_ARGUMENTS.iter().position(|&name| name == key).map(|i| self.numbers[i])
    }
}

// Barclay constructs scalar arguments before checking plugin ownership.
// Use the unexpanded operands here so that literal nulls from list files
// remain data. The parser has already rejected repeated scalar options.
pub(super) fn bind_values(args: &ParsedArguments<'_>) -> HtsResult<BoundValues> {
    let mut bound = BoundValues::default();
    for (key, value) in args.occurrences() {
        let Some(raw) = value else { continue; };
        match key {
            rf::AMBIGUOUS_FILTER_FRACTION_NAME => {
                if raw == "null" {
                    return Err(Failure(1, "Illegal argument value: Argument 'ambig-filter-frac' is not a nullable argument type.".into()));
                }
                bound.ambiguous_fraction = Some(decimal(key, raw)?);
            }
            rf::SOFT_CLIPPED_RATIO_THRESHOLD if raw != "null" => {
                bound.clipped_ratio = Some(decimal(key, raw)?);
            }
            rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD if raw != "null" => {
                bound.leading_trailing_ratio = Some(decimal(key, raw)?);
            }
            rf::READ_FILTER_TAG => bound.tag.set_name(raw),
            rf::READ_FILTER_TAG_COMP => bound.tag.set_comparison(raw)?,
            rf::READ_FILTER_TAG_OP => bound.tag.set_operator(raw)?,
            _ if raw == "null" => {
                let alias = match key {
                    rf::SAMPLE_NAME => "sample/sample",
                    rf::LIBRARY_NAME => "library/library",
                    rf::READ_NAME_LONG_NAME | rf::BLACK_LISTED_LANES_LONG_NAME
                    | rf::PL_FILTER_NAME_LONG_NAME | rf::READ_FILTER_EXPRESSION_LONG_NAME
                    | rf::READ_GROUP_BLACK_LIST_LONG_NAME | rf::KEEP_INTERVAL_NAME => key,
                    _ => continue,
                };
                return Err(Failure(1, format!("Non \"null\" value must be provided for '{alias}'")));
            }
            _ => {}
        }
    }
    Ok(bound)
}

pub(super) fn validate_dependencies(
    args: &ParsedArguments<'_>, defaults: &[&str],
) -> HtsResult<()> {
    let check = |key: &str, short: &str, owner: &str| {
        if args.has(key)
            && !defaults.contains(&owner)
            && !args.getAllUserEnabledReadFilterNames().any(|name| name == owner)
        {
            return Err(Failure(1, format!(
                "Argument \"{short}/{key}\" is only valid when the argument \"{owner}\" is specified"
            )));
        }
        Ok(())
    };
    for (spec, owner) in ARGUMENTS {
        // ReadWalker registers the two MQ fields separately. Their position
        // in the 4.7.0.0 descriptor is just before OverclippedReadFilter.
        if spec.name == rf::FILTER_TOO_SHORT_NAME {
            check(rf::MINIMUM_MAPPING_QUALITY_NAME, "", "MappingQualityReadFilter")?;
            check(rf::MAXIMUM_MAPPING_QUALITY_NAME, "", "MappingQualityReadFilter")?;
        }
        check(spec.name, spec.short, owner)?;
    }
    Ok(())
}

// Barclay validates mutual exclusions and required fields only after the
// descriptor has emitted its warnings and checked the requested names.
pub(super) fn validate_values(
    args: &ParsedArguments<'_>, read_length_default: bool,
) -> HtsResult<()> {
    if args.getAllUserEnabledReadFilterNames().next().is_none() {
        return Ok(());
    }
    for (spec, owner) in ARGUMENTS {
        let key = spec.name;
        match key {
            rf::AMBIGUOUS_FILTER_FRACTION_NAME | rf::SOFT_CLIPPED_RATIO_THRESHOLD => {
                let second = if key == rf::AMBIGUOUS_FILTER_FRACTION_NAME {
                    rf::AMBIGUOUS_FILTER_BASES_NAME
                } else {
                    rf::SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD
                };
                if args.has(key) && args.has(second) {
                    return Err(Failure(1, format!(
                        "Argument '{key}' cannot be used in conjunction with argument(s) {second}"
                    )));
                }
                continue;
            }
            rf::MAX_READ_LENGTH_ARG_NAME if read_length_default => continue,
            rf::MAX_READ_LENGTH_ARG_NAME | rf::KEEP_REVERSE_STRAND_ONLY_NAME
            | rf::KEEP_READ_GROUP_LONG_NAME | rf::READ_FILTER_TAG => {}
            _ if spec.collection => {}
            _ => continue,
        }
        if args.get(key).is_none()
            && args.getAllUserEnabledReadFilterNames().any(|name| name.as_str() == *owner)
        {
            return Err(Failure(1, format!("Argument {key} was missing: Argument '{key}' is required")));
        }
    }
    Ok(())
}

fn decimal(name: &str, raw: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))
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
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;
    let Some(oa) = read.getAttribute("OA").map_err(bad_record)? else {
        return Ok(true);
    };
    let Some(mate) = read.getAttribute("XM").map_err(bad_record)? else {
        return Ok(true);
    };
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
    let delimiter = i32::from(b',');
    let comma = oa.indexOf_char(delimiter);
    let contig = if comma < 0 {
        oa
    } else {
        // String.split(",") removes every trailing empty field.
        if comma == 0 && oa.as_units().iter().all(|&unit| unit == delimiter as u16) {
            return Err(bad_record(
                "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
            ));
        }
        oa.substring_range(0, comma)
            .map_err(|_| bad_record("Invalid original alignment tag"))?
    };
    Ok(contig == as_string(mate)?)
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
    ReadLengthNullMaximum(i32),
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
}

impl<'a> Filter<'a> {
    pub(crate) fn parse(
        name: &str,
        args: &'a ParsedArguments<'_>,
        min: i32,
        max: i32,
    ) -> HtsResult<Self> {
        Self::parse_bound(name, args, min, max, None, None)
    }

    /// Shared ReadWalker bindings are already validated. Callers supplying
    /// one filter directly continue to parse just that filter's arguments.
    pub(super) fn parse_bound(
        name: &str,
        args: &'a ParsedArguments<'_>,
        min: i32,
        max: i32,
        default_length: Option<i32>,
        bound: Option<&BoundValues>,
    ) -> HtsResult<Self> {
        let configured = |key: &str, fallback: i32| -> HtsResult<i32> {
            match bound.and_then(|values| values.number(key)) {
                Some(value) => Ok(value.unwrap_or(fallback)),
                None => number(args, key, fallback),
            }
        };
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
                super::tp_valid::FlowBasedTPAttributeValidReadFilter(configured("read-filter-max-hmer", 12)?),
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
                let maximum = match default_length {
                    Some(_) => args.get("max-read-length"),
                    None => Some(required("max-read-length")?),
                };
                let minimum = configured("min-read-length", default_length.unwrap_or(1))?;
                if maximum == Some("null") {
                    Self::ReadLengthNullMaximum(minimum)
                } else {
                    Self::ReadLength(ReadLengthReadFilter {
                        minimum, maximum: configured("max-read-length", i32::MAX)?,
                    })
                }
            }
            "FragmentLengthReadFilter" => Self::FragmentLength(FragmentLengthReadFilter {
                minimum: configured("min-fragment-length", 0)?,
                maximum: configured("max-fragment-length", 1_000_000)?,
            }),
            "ReadStrandFilter" => Self::ReadStrand(required("keep-reverse-strand-only")? == "true"),
            "ReadNameReadFilter" => Self::ReadName(values("read-name")?),
            "ReadGroupReadFilter" => {
                let group = required("keep-read-group")?;
                Self::ReadGroup((group != "null").then_some(group))
            }
            "SampleReadFilter" => Self::Sample(values("sample")?),
            "LibraryReadFilter" => Self::Library(values("library")?),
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
                Self::MateDistant(configured("mate-too-distant-length", 1000)?)
            }
            "ExcessiveEndClippedReadFilter" => {
                Self::ExcessiveEndClipped(configured("max-clipped-bases", 1000)?)
            }
            "OverclippedReadFilter" => Self::Overclipped(
                configured("filter-too-short", 30)?,
                args.get("dont-require-soft-clips-both-ends") == Some("true"),
            ),
            "AmbiguousBaseReadFilter" => Self::AmbiguousBase(
                match bound {
                    Some(values) => values.ambiguous_fraction,
                    None => args.get(rf::AMBIGUOUS_FILTER_FRACTION_NAME)
                        .map(|raw| decimal(rf::AMBIGUOUS_FILTER_FRACTION_NAME, raw)).transpose()?,
                }.unwrap_or(0.05),
                args.get("ambig-filter-bases").filter(|raw| *raw != "null")
                    .map(|_| configured("ambig-filter-bases", 0))
                    .transpose()?,
            ),
            "SoftClippedReadFilter" => {
                let ends = args.has("max-soft-clipped-leading-trailing-ratio");
                let key = if ends {
                    "max-soft-clipped-leading-trailing-ratio"
                } else {
                    "max-soft-clipped-ratio"
                };
                let maximum = match bound {
                    Some(values) if ends => values.leading_trailing_ratio,
                    Some(values) => values.clipped_ratio,
                    None => args.get(key).filter(|&raw| raw != "null")
                        .map(|raw| decimal(key, raw)).transpose()?,
                };
                Self::SoftClipped(maximum, ends)
            }
            "ReadTagValueFilter" => {
                let name = required(rf::READ_FILTER_TAG)?;
                Self::ReadTagValue(match bound {
                    Some(values) => values.tag.filter(name),
                    None => read_tag::native::ReadTagValueFilter::new(
                        name, args.get(rf::READ_FILTER_TAG_COMP), args.get(rf::READ_FILTER_TAG_OP),
                    )?,
                })
            }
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
            Self::MappingQuality(min, max) => (*min..=*max).contains(&read.getMappingQuality()),
            Self::ReadLength(filter) => filter.test(getLength(read)?),
            Self::ReadLengthNullMaximum(minimum) => {
                // Java unboxes the nullable upper bound only if the lower
                // bound passed. Earlier filters may have rejected all reads.
                if getLength(read)? >= *minimum {
                    return Err(bad_record(
                        "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because \"this.maxReadLength\" is null"
                    ));
                }
                false
            }
            Self::FragmentLength(filter) => {
                filter.test(read.getReadPairedFlag(), read.getInferredInsertSize())
            }
            Self::ReadStrand(reverse) => read.getReadNegativeStrandFlag() == *reverse,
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
            Self::AlignmentAgreesWithHeader => {
                // Like SampleReadFilter, the negated delegate sees no header.
                // The unplaced case dereferences it one call later.
                if inverted {
                    let method = if wellformed::mapped(read) {
                        "getSequenceIndex(String)"
                    } else {
                        "getSequence(int)"
                    };
                    return Err(bad_record(format!(
                        "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.{method}\" because \"header\" is null"
                    )));
                }
                !wellformed::mapped(read)
                    || dictionary
                        .getSequence(read.getReferenceName())
                        .is_some_and(|seq| read.getAlignmentStart() <= seq.getSequenceLength())
            }
            Self::ReadName(names) => read
                .tryGetReadName()
                .map_err(bad_record)?
                .is_some_and(|name| names.contains(name)),
            Self::ReadGroup(group) => {
                // ReadGroupReadFilter obtains the RG first, then tests
                // readGroup != null before evaluating rg.equals(...).
                let rg = read_group(read)?;
                if let Some(group) = group {
                    rg.ok_or_else(|| bad_record(
                        "java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"rg\" is null"
                    ))? == *group
                } else {
                    false
                }
            }
            Self::Sample(names) | Self::Library(names) => {
                let group = read_group_record(read, inverted)?;
                let value = group.and_then(|rg| {
                    if matches!(self, Self::Sample(_)) {
                        rg.getSample()
                    } else {
                        rg.getLibrary()
                    }
                });
                value.is_some_and(|name| names.contains(name))
            }
            Self::ReadTagValue(filter) => filter.test(read)?,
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
