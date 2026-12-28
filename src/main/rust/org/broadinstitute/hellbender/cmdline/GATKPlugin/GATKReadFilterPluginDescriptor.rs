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
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) mod header {
    use crate::command_line_program::{Argument, ArgumentExceptionSite, Cardinality, ReadFilterField};
    use crate::reference_types::{Failure, HtsResult as Result};
    use jni::{objects::JObject, JNIEnv};
    use std::collections::BTreeMap;

    pub(crate) use super::NAMES;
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
    fn missingConstructor(packages: &str) -> Option<&'static str> {
        const PACKAGE: &str = "org.broadinstitute.hellbender.tools.spark.pathseq";
        let selected = packages.split(',').map(str::trim).any(|p| {
            p == PACKAGE
                || PACKAGE
                    .strip_prefix(p)
                    .is_some_and(|rest| rest.starts_with('.'))
        });
        selected.then_some("org.broadinstitute.hellbender.tools.spark.pathseq.HostAlignmentReadFilter")
    }

    fn constructorMessage(plugin: &str) -> String {
        format!("Problem making an instance of plugin class {plugin} Do check that the class has a non-arg constructor")
    }

    pub(crate) fn checkPluginConstructors(packages: &str) -> Result<()> {
        if let Some(plugin) = missingConstructor(packages) {
            return Err(Failure(3, format!(
                "org.broadinstitute.barclay.argparser.CommandLineException$CommandLineParserInternalException: {}",
                constructorMessage(plugin),
            )));
        }
        Ok(())
    }

    /// A ReadWalker with a single plugin descriptor fails during parser construction,
    /// before any arguments are processed or output files opened. The filter is a
    /// GATK class with no nullary constructor. Keep Barclay and the JDK responsible
    /// for rendering the exception chain and eliding common frames.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn checkSingleReadFilterDescriptor(env: &mut JNIEnv, packages: &str) -> Result<()> {
        use crate::java_stack_trace::{add_frames, diagnostic, Site};
        const PARSER: &str = "org.broadinstitute.barclay.argparser.CommandLineArgumentParser";
        const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
        const FILTER: &str = "org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor";
        let Some(plugin) = missingConstructor(packages) else { return Ok(()) };
        env.with_local_frame(96, |env| -> Result<()> {
            let parser = |method, line| Site::new(PARSER, method, "CommandLineArgumentParser.java", line);
            let descriptor = |line| Site::new(FILTER, "createInstanceForPlugin", "GATKReadFilterPluginDescriptor.java", line);
            let program = |method, line| Site::new(PROGRAM, method, "CommandLineProgram.java", line);
            let call = [descriptor(160), descriptor(25), parser("findPluginsForDescriptor", 385)];
            let signature = env.new_string(format!("{plugin}.<init>()"))?;
            let missing = env.new_object("java/lang/NoSuchMethodException", "(Ljava/lang/String;)V", &[(&signature).into()])?;
            add_frames(env, &missing, &[
                Site::java_base("java.lang.Class", "getConstructor0", "Class.java", 3587),
                Site::java_base("java.lang.Class", "newInstance", "Class.java", 628),
            ])?;
            add_frames(env, &missing, &call)?;

            let name = env.new_string(plugin)?;
            let cause = env.new_object("java/lang/InstantiationException", "(Ljava/lang/String;)V", &[(&name).into()])?;
            env.call_method(&cause, "initCause", "(Ljava/lang/Throwable;)Ljava/lang/Throwable;", &[(&missing).into()])?;
            Site::java_base("java.lang.Class", "newInstance", "Class.java", 641).attach(env, &cause)?;
            add_frames(env, &cause, &call)?;

            let description = constructorMessage(plugin);
            let message = env.new_string(&description)?;
            let exception = env.new_object(
                "org/broadinstitute/barclay/argparser/CommandLineException$CommandLineParserInternalException",
                "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                &[(&message).into(), (&cause).into()],
            )?;
            parser("findPluginsForDescriptor", 388).attach(env, &exception)?;
            env.throw(jni::objects::JThrowable::from(exception))?;
            let [_, run, entry, main] = crate::command_line_program::commandLineCallerSites();
            Err(diagnostic(env, Failure(3, description), &[
                parser("lambda$createCommandLinePluginArgumentDefinitions$1", 368),
                Site::java_base("java.util.Collections$SingletonList", "forEach", "Collections.java", 4967),
                parser("createCommandLinePluginArgumentDefinitions", 364),
                parser("<init>", 126),
                program("getCommandLineParser", 493),
                program("parseArgs", 244),
                program("instanceMain", 218),
                run, entry, main,
            ]))
        })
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
        /// Explicit filters are looked up in allDiscoveredReadFilters, even if
        /// the descriptor also owns a default instance with the same name.
        /// Barclay allows a default through validation when a restricted package
        /// scan omits it. Only makeReadFilter then attempts to use the null entry.
        #[cfg(feature = "jdk-math")]
        pub(crate) fn checkUserEnabledInstances(&self) -> Result<()> {
            let missing = |name: &String| {
                self.isDefault(name) && !self.discovered.contains(&name.as_str())
            };
            // getUserEnabledInstances negates immediately. A non-inverted null
            // only fails later in CountingReadFilter.fromList when headers are set.
            let inverted = self.userEnabledInvertedReadFilterNames.iter().any(missing);
            if !inverted && !self.userEnabledReadFilterNames.iter().any(missing) {
                return Ok(());
            }
            use crate::java_stack_trace::{CallerScope, Site};
            const FILTER: &str = "org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor";
            const COUNTING: &str = "org.broadinstitute.hellbender.engine.filters.CountingReadFilter";
            let descriptor = |method, line| Site::new(FILTER, method, "GATKReadFilterPluginDescriptor.java", line);
            let each = Site::java_base("java.util.ArrayList", "forEach", "ArrayList.java", 1511);
            let failure = if inverted {
                Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.filters.ReadFilter.negate()" because the return value of "java.util.Map.get(Object)" is null"#.into())
                    .at_runtime(&[
                        descriptor("lambda$getUserEnabledInstances$6", 229),
                        each,
                        descriptor("getUserEnabledInstances", 228),
                        descriptor("getResolvedInstances", 212),
                        descriptor("getMergedReadFilter", 445),
                    ])
            } else {
                Failure(3, r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.filters.ReadFilter.setHeader(htsjdk.samtools.SAMFileHeader)" because "f" is null"#.into())
                    .at_runtime(&[
                        Site::new(COUNTING, "lambda$fromList$0", "CountingReadFilter.java", 56),
                        each,
                        Site::new(COUNTING, "fromList", "CountingReadFilter.java", 56),
                        descriptor("getMergedReadFilter", 446),
                    ])
            };
            Err(failure.at_runtime(&[
                descriptor("getMergedCountingReadFilter", 421),
                Site::new("org.broadinstitute.hellbender.engine.GATKTool", "makeReadFilter", "GATKTool.java", 290),
                Site::new("org.broadinstitute.hellbender.engine.ReadWalker", "traverse", "ReadWalker.java", 96),
            ]).at_callers(&CallerScope::frames()))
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


#[cfg(feature="jvm-free")]
#[allow(non_snake_case)]
pub(crate) mod native {
    use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
    use super::NAMES;
    use crate::failure::{Failure,HtsResult};
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
    use rupicard_jdk::java::util::hash_set::HashSet;

    pub(crate) fn warning(message:impl std::fmt::Display) {
        let date=rupicard_jdk::java::util::date::now_string();
        let time=date.split_ascii_whitespace().nth(3).unwrap_or_default();
        let ms=std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default().subsec_millis();
        eprintln!("{time}.{ms:03} WARN  GATKReadFilterPluginDescriptor - {message}");
    }
    fn unsupportedTree() -> Failure {
        Failure(69, "Unsupported Java hash set tree for read filter names".into())
    }

    // The descriptor uses HashSet(Collection) for the ordered intersections
    // it displays. Borrow the names rather than copying each string.
    fn hashOrder<'a>(names: &[&'a str]) -> HtsResult<Vec<&'a str>> {
        let set = HashSet::fromCollection(names.iter().copied()).map_err(|_| unsupportedTree())?;
        let result = set.iter().map_err(|_| unsupportedTree())?.copied().collect();
        Ok(result)
    }

    fn checkDuplicates(names: &[String], action: &str) -> HtsResult<()> {
        if names.len() < 2 { return Ok(()); }
        // Utils.getDuplicatedItems uses a default HashSet via Collectors.toSet.
        // In particular, repeated input does not determine its capacity.
        let mut duplicates = HashSet::new();
        for (i, name) in names.iter().enumerate() {
            if names[..i].contains(name) {
                duplicates.add(name.as_str()).map_err(|_| unsupportedTree())?;
            }
        }
        let mut ordered = duplicates.iter().map_err(|_| unsupportedTree())?.copied();
        if let Some(first) = ordered.next() {
            let mut joined = first.to_owned();
            for name in ordered {
                joined.push_str(", ");
                joined.push_str(name);
            }
            return Err(Failure(1, format!(
                "Illegal argument value: The read filter(s) are {action} more than once: {joined}"
            )));
        }
        Ok(())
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
        if args.getAllUserEnabledReadFilterNames().next().is_none() { return Ok(()); }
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

    pub(crate) fn validateAndResolvePlugins(
        args: &ParsedArguments<'_>, defaults: &[&str],
    ) -> HtsResult<()> {
        let enabled = args.getUserEnabledReadFilterNames();
        let disabled = args.getUserDisabledReadFilterNames();
        let inverted = args.getUserEnabledInvertedReadFilterNames();
        // Dependent argument checks run before this method. With no explicit
        // filter names none of the intersections or warnings below can fire.
        if enabled.is_empty() && disabled.is_empty() && inverted.is_empty() {
            return Ok(());
        }
        checkDuplicates(enabled, "enabled")?;
        checkDuplicates(disabled, "disabled")?;
        if !disabled.is_empty() && args.getAllUserEnabledReadFilterNames().any(|n| disabled.contains(n)) {
            let all: Vec<_> = args.getAllUserEnabledReadFilterNames().map(String::as_str).collect();
            let mut both = hashOrder(&all)?;
            both.retain(|n| disabled.iter().any(|s| s.as_str() == *n));
            return Err(Failure(1, format!(
                "The read filter(s): {} are both enabled and disabled", both.join(", ")
            )));
        }
        if enabled.iter().any(|n| inverted.contains(n)) {
            // 4.7.0.0 formats the preceding, empty intersection in this error.
            return Err(Failure(1, "The read filter(s):  are both enabled and inverted".into()));
        }
        let configured = crate::config_factory_native::restrictedReadFilters();
        let names = configured.as_deref().unwrap_or(NAMES);
        for n in disabled {
            if !names.contains(&n.as_str()) {
                return Err(Failure(1, format!("Illegal argument value: Disabled filter ({n}) does not exist")));
            }
            if !defaults.contains(&n.as_str()) {
                warning(format_args!("Disabled filter ({n}) is not enabled by this tool"));
            }
        }
        let check_inverted = !args.getDisableToolDefaultReadFilters() && !inverted.is_empty();
        if enabled.iter().any(|n| defaults.contains(&n.as_str()))
            || (check_inverted && inverted.iter().any(|n| defaults.contains(&n.as_str())))
        {
            let mut order = hashOrder(defaults)?;
            for n in order.iter().copied().filter(|n| enabled.iter().any(|s| s.as_str() == *n)) {
                warning(format_args!("Redundant enabled filter ({n}) is enabled for this tool by default"));
            }
            if check_inverted {
                order.retain(|n| inverted.iter().any(|s| s.as_str() == *n));
                if !order.is_empty() {
                    return Err(Failure(1, format!(
                        "The read filter(s): [{}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter",
                        order.join(", ")
                    )));
                }
            }
        }

        // Barclay asks about every discovered dependent argument, even if
        // the user did not supply it. A parameterized default is therefore
        // a required predecessor and generates this warning when disabled.
        for name in disabled {
            if defaults.contains(&name.as_str()) && (name == "MappingQualityReadFilter"
                || crate::read_walker_native::library::ARGUMENTS.iter()
                    .any(|(_, owner)| *owner == name.as_str()))
            {
                warning(format_args!("Values were supplied for ({name}) that is also disabled"));
            }
        }
        // Unknown names are checked after warnings but before validateValues
        // can reject a missing required argument from another plugin.
        for n in args.getAllUserEnabledReadFilterNames() {
            if !names.contains(&n.as_str()) && !defaults.contains(&n.as_str()) {
                return Err(Failure(1, format!("Unrecognized read filter name: {n}")));
            }
        }
        Ok(())
    }
}
