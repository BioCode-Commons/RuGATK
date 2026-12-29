//! Resolve the read filters implemented by the Rust ReadWalker.
mod discovered {
    /// Filter classes available to createInstanceForPlugin in the default release package scan.
    pub(crate) const NAMES: &[&str] = &[
        "AlignmentAgreesWithHeaderReadFilter",
        "AllowAllReadsReadFilter",
        "AmbiguousBaseReadFilter",
        "CigarContainsNoNOperator",
        "ExcessiveEndClippedReadFilter",
        "FirstOfPairReadFilter",
        "FlowBasedTPAttributeSymetricReadFilter",
        "FlowBasedTPAttributeValidReadFilter",
        "FragmentLengthReadFilter",
        "GoodCigarReadFilter",
        "HasReadGroupReadFilter",
        "HmerQualitySymetricReadFilter",
        "IntervalOverlapReadFilter",
        "JexlExpressionReadTagValueFilter",
        "LibraryReadFilter",
        "MappedReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappingQualityNotZeroReadFilter",
        "MappingQualityReadFilter",
        "MatchingBasesAndQualsReadFilter",
        "MateDifferentStrandReadFilter",
        "MateDistantReadFilter",
        "MateOnSameContigOrNoMappedMateReadFilter",
        "MateUnmappedAndUnmappedReadFilter",
        "MetricsReadFilter",
        "NonChimericOriginalAlignmentReadFilter",
        "NonZeroFragmentLengthReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "NotOpticalDuplicateReadFilter",
        "NotProperlyPairedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotSupplementaryAlignmentReadFilter",
        "OverclippedReadFilter",
        "PairedReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "PlatformReadFilter",
        "PlatformUnitReadFilter",
        "PrimaryLineReadFilter",
        "ProperlyPairedReadFilter",
        "ReadGroupBlackListReadFilter",
        "ReadGroupHasFlowOrderReadFilter",
        "ReadGroupReadFilter",
        "ReadLengthEqualsCigarLengthReadFilter",
        "ReadLengthReadFilter",
        "ReadNameReadFilter",
        "ReadStrandFilter",
        "ReadTagValueFilter",
        "SampleReadFilter",
        "SecondOfPairReadFilter",
        "SeqIsStoredReadFilter",
        "SoftClippedReadFilter",
        "ValidAlignmentEndReadFilter",
        "ValidAlignmentStartReadFilter",
        "WellformedFlowBasedReadFilter",
        "WellformedReadFilter",
    ];
}
pub(crate) use discovered::NAMES;

#[allow(non_snake_case)]
pub(crate) mod native {
    use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
    use super::NAMES;
    use crate::failure::{Failure,HtsResult};
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
    use rupicard_jdk::java::util::hash_set::BorrowedStringSet;

    pub(crate) fn warning(message:impl std::fmt::Display) {
        let date=rupicard_jdk::java::util::date::now_string();
        let time=date.split_ascii_whitespace().nth(3).unwrap_or_default();
        let ms=std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default().subsec_millis();
        eprintln!("{time}.{ms:03} WARN  GATKReadFilterPluginDescriptor - {message}");
    }

    // Only discovered plugins contribute their own named arguments.
    pub(crate) fn isAvailable(names: &[&str], option: &str) -> bool {
        use crate::read_filter_argument_definitions as rf;
        if matches!(option, rf::MINIMUM_MAPPING_QUALITY_NAME | rf::MAXIMUM_MAPPING_QUALITY_NAME) {
            return names.contains(&"MappingQualityReadFilter");
        }
        crate::read_walker_native::library::ARGUMENTS.iter()
            .all(|(spec, owner)| option != spec.name || names.contains(owner))
    }

    /// getUserEnabledInstances resolves the explicitly requested instance
    /// from the discovered plugins, even when a tool default shares its name.
    /// A missing default survives validation and fails after the writer opens.
    pub(crate) fn checkResolvedInstances(args: &ParsedArguments<'_>) -> HtsResult<()> {
        let Some(discovered) = crate::config_factory_native::restrictedReadFilters() else {
            return Ok(());
        };
        let missing = |name: &String| !discovered.contains(&name.as_str());
        if args.getUserEnabledInvertedReadFilterNames().iter().any(missing) {
            return Err(Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.filters.ReadFilter.negate()" because the return value of "java.util.Map.get(Object)" is null"#.into()));
        }
        if args.getUserEnabledReadFilterNames().iter().any(missing) {
            return Err(Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.filters.ReadFilter.setHeader(htsjdk.samtools.SAMFileHeader)" because "f" is null"#.into()));
        }
        Ok(())
    }

    pub(crate) fn validateAndResolvePlugins(args:&ParsedArguments<'_>,defaults:&[&str])->HtsResult<()> {
        validateWalkerPlugins(args, defaults, false)
    }

    /// Resolve requested names while the descriptor still holds the
    /// discovered filter set. ReadWalker accepts no additional ad hoc
    /// filters, so Barclay checks their names before required arguments.
    pub(crate) fn validateWalkerPlugins(
        args: &ParsedArguments<'_>, defaults: &[&str], resolve_names: bool,
    ) -> HtsResult<()> {
        let enabled=args.getUserEnabledReadFilterNames();
        let disabled=args.getUserDisabledReadFilterNames();
        let inverted=args.getUserEnabledInvertedReadFilterNames();
        for (names,action) in [(enabled,"enabled"),(disabled,"disabled")] {
            let duplicates = crate::utils::getDuplicatedItems(names);
            if !duplicates.is_empty() {
                let dup = duplicates.join(", ");
                return Err(Failure(1,format!("Illegal argument value: The read filter(s) are {action} more than once: {dup}")));
            }
        }
        if !disabled.is_empty() {
            // HashSet(Collection) uses the size before retainAll, including
            // inverted requests. Keep the original names for resolution.
            let all: Vec<_> = args.getAllUserEnabledReadFilterNames().map(String::as_str).collect();
            let selected = BorrowedStringSet::fromCollection(all.into_iter());
            let both: Vec<_> = selected.iter()
                .filter(|&n| disabled.iter().any(|d| d == n)).collect();
            if !both.is_empty() {
                return Err(Failure(1,format!("The read filter(s): {} are both enabled and disabled",both.join(", "))));
            }
        }
        if enabled.iter().any(|n|inverted.contains(n)) {
            // 4.7.0.0 formats the preceding, empty intersection in this error.
            return Err(Failure(1,"The read filter(s):  are both enabled and inverted".into()));
        }
        let configured = crate::config_factory_native::restrictedReadFilters();
        let names = configured.as_deref().unwrap_or(NAMES);
        for n in disabled {
            if !names.contains(&n.as_str()) {
                return Err(Failure(1,format!("Illegal argument value: Disabled filter ({n}) does not exist")));
            }
            if !defaults.contains(&n.as_str()) {
                warning(format_args!("Disabled filter ({n}) is not enabled by this tool"));
            }
        }
        if !defaults.is_empty() && (!enabled.is_empty() || !inverted.is_empty()) {
            let order = BorrowedStringSet::fromCollection(defaults.iter().copied());
            for n in order.iter().filter(|&n| enabled.iter().any(|s| s == n)) {
                warning(format_args!("Redundant enabled filter ({n}) is enabled for this tool by default"));
            }
            if !args.getDisableToolDefaultReadFilters() {
                let bad: Vec<_> = order.iter().filter(|&n| inverted.iter().any(|s| s == n)).collect();
                if !bad.is_empty() {
                    return Err(Failure(1,format!("The read filter(s): [{}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter",bad.join(", "))));
                }
            }
        }
        if resolve_names || configured.is_some() {
            for n in args.getAllUserEnabledReadFilterNames() {
                if !names.contains(&n.as_str()) && !defaults.contains(&n.as_str()) {
                    return Err(Failure(1, format!("Unrecognized read filter name: {n}")));
                }
            }
        }
        Ok(())
    }
}
