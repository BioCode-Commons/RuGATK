//! Resolve the read filters implemented by the Rust ReadWalker.
use super::{
    fragment_length_filter::FragmentLengthReadFilter,
    mapping_quality_filter::MappingQualityReadFilter, read_length_filter::ReadLengthReadFilter,
    source::Header,
};
use crate::{reference_types::HtsResult, sam_record_read::ReadData};

const WELLFORMED: &str = "WellformedReadFilter";
const MAPPING: &str = "MappingQualityReadFilter";
const LENGTH: &str = "ReadLengthReadFilter";
const FRAGMENT: &str = "FragmentLengthReadFilter";

pub(super) enum Filter {
    Wellformed,
    Mapping(MappingQualityReadFilter),
    Length(ReadLengthReadFilter),
    Fragment(FragmentLengthReadFilter),
}

impl Filter {
    pub fn test(&self, read: &mut ReadData, header: &Header) -> HtsResult<bool> {
        Ok(match self {
            Self::Wellformed => return crate::wellformed_read_filter::test(read, header),
            Self::Mapping(f) => f.test(read.getMappingQuality()?),
            Self::Length(f) => f.test(read.getLength()? as i32),
            Self::Fragment(f) => f.test(read.flags() & 1 != 0, read.getFragmentLength()?),
        })
    }
}

#[derive(Default)]
pub(super) struct FilterArguments<'a> {
    enabled: Vec<&'a str>,
    mapping_min: Option<i32>,
    mapping_max: Option<i32>,
    length_min: Option<i32>,
    length_max: Option<i32>,
    fragment_min: Option<i32>,
    fragment_max: Option<i32>,
}

impl<'a> FilterArguments<'a> {
    pub fn enable(&mut self, name: &'a str) -> Result<(), String> {
        if !matches!(name, WELLFORMED | MAPPING | LENGTH | FRAGMENT) {
            return Err(format!("Unsupported read filter: {name}"));
        }
        if self.enabled.contains(&name) {
            return Err(format!("Read filter was enabled more than once: {name}"));
        }
        self.enabled.push(name);
        Ok(())
    }

    pub fn number(&mut self, flag: &str) -> Option<&mut Option<i32>> {
        match flag {
            "--minimum-mapping-quality" => Some(&mut self.mapping_min),
            "--maximum-mapping-quality" => Some(&mut self.mapping_max),
            "--min-read-length" => Some(&mut self.length_min),
            "--max-read-length" => Some(&mut self.length_max),
            "--min-fragment-length" => Some(&mut self.fragment_min),
            "--max-fragment-length" => Some(&mut self.fragment_max),
            _ => None,
        }
    }

    pub fn resolve(
        self,
        disable_all: bool,
        disable_wellformed: bool,
    ) -> Result<Vec<Filter>, String> {
        for (name, supplied) in [
            (
                MAPPING,
                self.mapping_min.is_some() || self.mapping_max.is_some(),
            ),
            (
                LENGTH,
                self.length_min.is_some() || self.length_max.is_some(),
            ),
            (
                FRAGMENT,
                self.fragment_min.is_some() || self.fragment_max.is_some(),
            ),
        ] {
            if supplied && !self.enabled.contains(&name) {
                return Err(format!(
                    "Read filter arguments require --read-filter {name}"
                ));
            }
        }
        let mut result = Vec::new();
        for name in self.enabled {
            result.push(match name {
                WELLFORMED if disable_wellformed => {
                    return Err(format!("{name} is both enabled and disabled"))
                }
                WELLFORMED if !disable_all => continue,
                WELLFORMED => Filter::Wellformed,
                MAPPING => Filter::Mapping(MappingQualityReadFilter {
                    minimum: self.mapping_min.unwrap_or(10),
                    maximum: self.mapping_max,
                }),
                LENGTH => Filter::Length(ReadLengthReadFilter {
                    minimum: self.length_min.unwrap_or(1),
                    maximum: self
                        .length_max
                        .ok_or("Argument max-read-length was missing: Argument 'max-read-length' is required")?,
                }),
                FRAGMENT => Filter::Fragment(FragmentLengthReadFilter {
                    minimum: self.fragment_min.unwrap_or(0),
                    maximum: self.fragment_max.unwrap_or(1_000_000),
                }),
                _ => unreachable!("filter name validated on enable"),
            });
        }
        Ok(result)
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) mod header {
    use crate::command_line_program::{Argument, Cardinality, ReadFilterField};
    use crate::reference_types::{Failure, HtsResult as Result};
    use jni::{objects::JObject, JNIEnv};
    use std::collections::BTreeMap;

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

    #[derive(Default)]
    pub(crate) struct GATKReadFilterPluginDescriptor {
        pub userEnabledReadFilterNames: Vec<String>,
        pub userEnabledInvertedReadFilterNames: Vec<String>,
        pub userDisabledReadFilterNames: Vec<String>,
        pub disableToolDefaultReadFilters: bool,
        pub arguments: BTreeMap<&'static str, Vec<String>>,
        pub discovered: Vec<&'static str>,
    }
    /// Barclay discovers these additional GATK classes when configured to scan PathSeq;
    /// the first lacks the nullary constructor required by createInstanceForPlugin.
    /// Their order comes from the pinned application JAR's class entries.
    pub(crate) fn checkPluginConstructors(packages: &str) -> Result<()> {
        const PACKAGE: &str = "org.broadinstitute.hellbender.tools.spark.pathseq";
        let selected = packages.split(',').map(str::trim).any(|p| {
            p == PACKAGE
                || PACKAGE
                    .strip_prefix(p)
                    .is_some_and(|rest| rest.starts_with('.'))
        });
        if selected {
            return Err(Failure(3,format!("org.broadinstitute.barclay.argparser.CommandLineException$CommandLineParserInternalException: Problem making an instance of plugin class {PACKAGE}.HostAlignmentReadFilter Do check that the class has a non-arg constructor")));
        }
        Ok(())
    }
    const DEFAULT: &str = "WellformedReadFilter";

    fn list<'j>(env: &mut JNIEnv<'j>, values: &[String]) -> Result<JObject<'j>> {
        let r = env.new_object("java/util/ArrayList", "()V", &[])?;
        for v in values {
            let s = env.new_string(v)?;
            env.call_method(&r, "add", "(Ljava/lang/Object;)Z", &[(&s).into()])?;
            env.delete_local_ref(s)?;
        }
        Ok(r)
    }
    fn setString(env: &mut JNIEnv, set: &JObject) -> Result<String> {
        let result = crate::reference_types::text(env, set, "toString")?;
        Ok(result
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(&result)
            .to_owned())
    }
    /// Utils.getDuplicatedItems uses java.util.HashSet both for seen items and its return value.
    fn getDuplicatedItems(env: &mut JNIEnv, values: &[String]) -> Result<Option<String>> {
        if values.len() < 2 {
            return Ok(None);
        }
        let seen = env.new_object("java/util/HashSet", "()V", &[])?;
        let dup = env.new_object("java/util/HashSet", "()V", &[])?;
        let mut found = false;
        for s in values {
            let s = env.new_string(s)?;
            if !env
                .call_method(&seen, "add", "(Ljava/lang/Object;)Z", &[(&s).into()])?
                .z()?
            {
                env.call_method(&dup, "add", "(Ljava/lang/Object;)Z", &[(&s).into()])?;
                found = true;
            }
            env.delete_local_ref(s)?;
        }
        if found {
            Ok(Some(setString(env, &dup)?))
        } else {
            Ok(None)
        }
    }
    fn intersection(env: &mut JNIEnv, left: &[String], right: &[String]) -> Result<Option<String>> {
        if left.is_empty() || right.is_empty() {
            return Ok(None);
        }
        let left = list(env, left)?;
        let right = list(env, right)?;
        let set = env.new_object(
            "java/util/HashSet",
            "(Ljava/util/Collection;)V",
            &[(&left).into()],
        )?;
        env.call_method(
            &set,
            "retainAll",
            "(Ljava/util/Collection;)Z",
            &[(&right).into()],
        )?;
        if env.call_method(&set, "isEmpty", "()Z", &[])?.z()? {
            Ok(None)
        } else {
            Ok(Some(setString(env, &set)?))
        }
    }
    fn error(message: String) -> Failure {
        Failure(1, message)
    }
    fn warn(message: String) {
        eprintln!("WARN  GATKReadFilterPluginDescriptor - {message}");
    }

    impl GATKReadFilterPluginDescriptor {
        fn getAllUserEnabledReadFilterNames(&self) -> Vec<String> {
            self.userEnabledReadFilterNames
                .iter()
                .chain(&self.userEnabledInvertedReadFilterNames)
                .cloned()
                .collect()
        }
        pub(crate) fn allowed(&self) -> Vec<String> {
            let mut enabled = self.getAllUserEnabledReadFilterNames();
            enabled.push(DEFAULT.into());
            enabled
        }
        fn isDependentArgumentAllowed(&self, name: &str) -> bool {
            name == DEFAULT
                || self
                    .userEnabledReadFilterNames
                    .iter()
                    .chain(&self.userEnabledInvertedReadFilterNames)
                    .any(|s| s == name)
        }
        pub(crate) fn setArgumentValues(
            &mut self,
            env: &mut JNIEnv,
            field: &Argument,
            meta: ReadFilterField,
            values: Vec<String>,
        ) -> Result<()> {
            match field.name {
                "read-filter" => self.userEnabledReadFilterNames = values,
                "inverted-read-filter" => self.userEnabledInvertedReadFilterNames = values,
                "disable-read-filter" => self.userDisabledReadFilterNames = values,
                "disable-tool-default-read-filters" => {
                    self.disableToolDefaultReadFilters = values
                        .first()
                        .is_some_and(|s| s.eq_ignore_ascii_case("true"))
                }
                _ => {
                    if let Some(v) = values.first() {
                        let conversion = match field.kind {
                            "Integer" => {
                                Some(("java/lang/Integer", "parseInt", "(Ljava/lang/String;)I"))
                            }
                            "Double" => {
                                Some(("java/lang/Double", "parseDouble", "(Ljava/lang/String;)D"))
                            }
                            "Float" => {
                                Some(("java/lang/Float", "parseFloat", "(Ljava/lang/String;)F"))
                            }
                            _ => None,
                        };
                        if let Some((class, method, signature)) = conversion {
                            let string = env.new_string(v)?;
                            if let Err(e) = env.call_static_method(
                                class,
                                method,
                                signature,
                                &[(&string).into()],
                            ) {
                                if env.exception_check()? {
                                    let ex = env.exception_occurred()?;
                                    env.exception_clear()?;
                                    if env.is_instance_of(&ex, "java/lang/NumberFormatException")? {
                                        return Err(error(format!("Argument {} has a bad value: {v}. Failure constructing '{}' from the string '{v}'.",field.name,field.kind)));
                                    }
                                    env.throw(ex)?;
                                }
                                return Err(e.into());
                            }
                        }
                        if !meta.allowed.is_empty() && !meta.allowed.contains(&v.as_str()) {
                            return Err(error(format!("Argument {} has a bad value: {v}. '{v}' is not a valid value for {}. Allowed values are Possible values: {{{}}} ",field.name,field.kind,meta.allowed.join(", "))));
                        }
                    }
                    self.arguments.insert(field.name, values);
                }
            }
            Ok(())
        }
        pub(crate) fn validatePluginArgumentValues(
            &self,
            env: &mut JNIEnv,
            fields: &[Argument],
        ) -> Result<()> {
            for f in fields {
                if let Cardinality::ReadFilter(ReadFilterField {
                    owner: Some(name), ..
                }) = f.cardinality
                {
                    if self.arguments.contains_key(f.name) && !self.isDependentArgumentAllowed(name)
                    {
                        return Err(error(format!("Argument \"{}/{}\" is only valid when the argument \"{}\" is specified",f.short,f.name,name)));
                    }
                }
            }
            self.validateAndResolvePlugins(env)
        }
        fn validateAndResolvePlugins(&self, env: &mut JNIEnv) -> Result<()> {
            if let Some(n) = getDuplicatedItems(env, &self.userEnabledReadFilterNames)? {
                return Err(error(format!(
                    "Illegal argument value: The read filter(s) are enabled more than once: {n}"
                )));
            }
            if let Some(n) = getDuplicatedItems(env, &self.userDisabledReadFilterNames)? {
                return Err(error(format!(
                    "Illegal argument value: The read filter(s) are disabled more than once: {n}"
                )));
            }
            let enabled = self.getAllUserEnabledReadFilterNames();
            if let Some(s) = intersection(env, &enabled, &self.userDisabledReadFilterNames)? {
                return Err(error(format!(
                    "The read filter(s): {s} are both enabled and disabled"
                )));
            }
            if intersection(
                env,
                &self.userEnabledReadFilterNames,
                &self.userEnabledInvertedReadFilterNames,
            )?
            .is_some()
            {
                // The upstream error interpolates the enabled/disabled intersection, already known empty.
                return Err(error(
                    "The read filter(s):  are both enabled and inverted".into(),
                ));
            }
            for n in &self.userDisabledReadFilterNames {
                if !self.discovered.contains(&n.as_str()) {
                    return Err(error(format!(
                        "Illegal argument value: Disabled filter ({n}) does not exist"
                    )));
                }
                if n != DEFAULT {
                    warn(format!("Disabled filter ({n}) is not enabled by this tool"));
                }
            }
            if self.userEnabledReadFilterNames.iter().any(|s| s == DEFAULT) {
                warn(format!(
                    "Redundant enabled filter ({DEFAULT}) is enabled for this tool by default"
                ));
            }
            if !self.disableToolDefaultReadFilters
                && self
                    .userEnabledInvertedReadFilterNames
                    .iter()
                    .any(|s| s == DEFAULT)
            {
                return Err(error(format!("The read filter(s): [{DEFAULT}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter")));
            }
            for n in &enabled {
                if n != DEFAULT && !self.discovered.contains(&n.as_str()) {
                    return Err(error(format!("Unrecognized read filter name: {n}")));
                }
            }
            Ok(())
        }
        pub(crate) fn validateValues(&self, fields: &[Argument]) -> Result<()> {
            for f in fields {
                let Cardinality::ReadFilter(meta) = f.cardinality else {
                    continue;
                };
                let Some(owner) = meta.owner else {
                    continue;
                };
                if !self.isDependentArgumentAllowed(owner) {
                    continue;
                }
                if self.arguments.contains_key(f.name) {
                    let conflicting = meta
                        .mutex
                        .iter()
                        .filter(|n| self.arguments.contains_key(**n))
                        .copied()
                        .collect::<Vec<_>>();
                    if !conflicting.is_empty() {
                        return Err(error(format!(
                            "Argument '{}' cannot be used in conjunction with argument(s) {}",
                            f.name,
                            conflicting.join(" ")
                        )));
                    }
                }
                if !meta.optional
                    && self
                        .arguments
                        .get(f.name)
                        .is_none_or(|v| meta.collection && v.is_empty())
                {
                    return Err(error(format!(
                        "Argument {} was missing: Argument '{}' is required",
                        f.name, f.name
                    )));
                }
            }
            Ok(())
        }
    }
}
