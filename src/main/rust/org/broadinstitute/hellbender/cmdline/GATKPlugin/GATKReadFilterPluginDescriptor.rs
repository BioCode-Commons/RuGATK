//! Resolve the read filters implemented by the Rust ReadWalker.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) mod header {
    use crate::command_line_program::{Argument, ArgumentExceptionSite, Cardinality, ReadFilterField};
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
        pub(crate) tool_defaults: &'static [&'static str],
        pub(crate) tool_default: Option<&'static str>,
        pub userEnabledReadFilterNames: Vec<String>,
        pub userEnabledInvertedReadFilterNames: Vec<String>,
        pub userDisabledReadFilterNames: Vec<String>,
        pub disableToolDefaultReadFilters: bool,
        pub arguments: BTreeMap<&'static str, Vec<String>>,
        pub numbers: BTreeMap<&'static str, f64>,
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
    pub(crate) fn getDuplicatedItems(env: &mut JNIEnv, values: &[String]) -> Result<Option<String>> {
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
    pub(crate) fn intersection(env: &mut JNIEnv, left: &[String], right: &[String]) -> Result<Option<String>> {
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
    fn warn(env: &mut JNIEnv, message: String) -> Result<()> {
        crate::logging_utils::log(
            env,
            "org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor",
            "warn",
            &message,
        )
    }

    impl GATKReadFilterPluginDescriptor {
        pub(crate) fn defaultReadFilter(&self) -> &'static str {
            self.tool_default.unwrap_or("WellformedReadFilter")
        }

        pub(crate) fn defaults(&self) -> impl Iterator<Item = &'static str> + '_ {
            self.tool_defaults.iter().copied().chain(
                self.tool_defaults.is_empty().then(|| self.defaultReadFilter())
            )
        }
        fn isDefault(&self, name: &str) -> bool {
            self.defaults().any(|n| n == name)
        }
        fn getAllUserEnabledReadFilterNames(&self) -> Vec<String> {
            self.userEnabledReadFilterNames
                .iter()
                .chain(&self.userEnabledInvertedReadFilterNames)
                .cloned()
                .collect()
        }
        pub(crate) fn allowed(&self) -> Vec<String> {
            let mut enabled = self.getAllUserEnabledReadFilterNames();
            enabled.extend(self.defaults().map(str::to_owned));
            enabled
        }
        fn isDependentArgumentAllowed(&self, name: &str) -> bool {
            self.isDefault(name)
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
                            let parsed = env.call_static_method(
                                class,
                                method,
                                signature,
                                &[(&string).into()],
                            );
                            match parsed {
                                Ok(value) => {
                                    let number = match field.kind {
                                        "Integer" => f64::from(value.i()?),
                                        "Float" => f64::from(value.f()?),
                                        "Double" => value.d()?,
                                        _ => unreachable!("registered numeric conversions"),
                                    };
                                    self.numbers.insert(field.name, number);
                                }
                                Err(e) => {
                                    if env.exception_check()? {
                                        let ex = env.exception_occurred()?;
                                        env.exception_clear()?;
                                        if env.is_instance_of(
                                            &ex,
                                            "java/lang/NumberFormatException",
                                        )? {
                                            return Err(error(format!("Argument {} has a bad value: {v}. Failure constructing '{}' from the string '{v}'.",field.name,field.kind)));
                                        }
                                        env.throw(ex)?;
                                    }
                                    return Err(e.into());
                                }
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
                        let failure = error(format!("Argument \"{}/{}\" is only valid when the argument \"{}\" is specified",f.short,f.name,name));
                        return Err(if self.tool_defaults.is_empty() {
                            failure
                        } else {
                            ArgumentExceptionSite::PluginDependency.error(failure)
                        });
                    }
                }
            }
            self.validateAndResolvePlugins(env, fields)
        }
        fn validateAndResolvePlugins(&self, env: &mut JNIEnv, fields: &[Argument]) -> Result<()> {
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
                if !self.isDefault(n) {
                    warn(
                        env,
                        format!("Disabled filter ({n}) is not enabled by this tool"),
                    )?;
                }
            }
            if !self.userEnabledReadFilterNames.is_empty() || !self.userEnabledInvertedReadFilterNames.is_empty() {
                let defaults = self.defaults().map(str::to_owned).collect::<Vec<_>>();
                if let Some(redundant) = intersection(env, &defaults, &self.userEnabledReadFilterNames)? {
                    // Only known tool-default class names can appear here.
                    for default in redundant.split(", ") {
                        warn(env, format!("Redundant enabled filter ({default}) is enabled for this tool by default"))?;
                    }
                }
                if !self.disableToolDefaultReadFilters {
                    if let Some(inverted) = intersection(env, &defaults, &self.userEnabledInvertedReadFilterNames)? {
                        let failure = error(format!("The read filter(s): [{inverted}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter"));
                        return Err(if self.tool_defaults.is_empty() {
                            failure
                        } else {
                            ArgumentExceptionSite::InvertedDefault.error(failure)
                        });
                    }
                }
            }
            // Barclay asks about dependent fields even when their values are
            // defaults. A disabled tool default therefore still causes a warning.
            for disabled in &self.userDisabledReadFilterNames {
                if self.isDefault(disabled) && fields.iter().any(|f| {
                    matches!(f.cardinality, Cardinality::ReadFilter(meta) if meta.owner == Some(disabled.as_str()))
                }) {
                    warn(env, format!("Values were supplied for ({disabled}) that is also disabled"))?;
                }
            }
            for n in &enabled {
                if !self.isDefault(n) && !self.discovered.contains(&n.as_str()) {
                    let failure = error(format!("Unrecognized read filter name: {n}"));
                    return Err(if self.tool_defaults.is_empty() {
                        failure
                    } else {
                        ArgumentExceptionSite::UnknownReadFilter.error(failure)
                    });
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
