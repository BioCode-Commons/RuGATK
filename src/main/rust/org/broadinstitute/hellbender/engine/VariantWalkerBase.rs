//! VariantWalkerBase's pre-transform, filter and post-transform traversal order.
#![allow(non_snake_case)]
use crate::{
    counting_variant_filter::CountingVariantFilter, variant_filter_library::ALLOW_ALL_VARIANTS,
    variant_transformer::VariantTransformer, variant_walker::VariantWalker,
};
use jni::{errors::Result, objects::JObject, JNIEnv};
pub(crate) struct VariantWalkerBase {
    preTransformer: VariantTransformer,
    filter: CountingVariantFilter,
    postTransformer: VariantTransformer,
}
pub(crate) fn makeVariantFilter() -> CountingVariantFilter {
    CountingVariantFilter::new(ALLOW_ALL_VARIANTS)
}
impl VariantWalkerBase {
    pub(crate) const DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES: i32 = 100_000;
    pub(crate) fn new(walker: &impl VariantWalker) -> Self {
        Self {
            filter: walker.makeVariantFilter(),
            preTransformer: walker.makePreVariantFilterTransformer(),
            postTransformer: walker.makePostVariantFilterTransformer(),
        }
    }
    pub(crate) fn variant_filter_summary(&self) -> String {
        self.filter.getSummaryLine()
    }
    pub(crate) fn preserves_record(&self) -> bool {
        matches!(self.preTransformer, VariantTransformer::Identity)
            && matches!(self.postTransformer, VariantTransformer::Identity)
    }
    pub(crate) fn getTransformedVariantStream<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        record: JObject<'j>,
    ) -> Result<Option<JObject<'j>>> {
        let variant = self.preTransformer.apply(env, record)?;
        if !self.filter.test(env, &variant)? {
            return Ok(None);
        }
        self.postTransformer.apply(env, variant).map(Some)
    }
}

/// The Rust traversal replaces Stream.map/filter/map/forEach. For an explicitly
/// requested error trace, capture those frames from this JVM's implementation
/// on the failing record. No input is sought and no variant callback is rerun.
pub(crate) fn traversalStreamFrames(
    env: &mut JNIEnv,
    record: &JObject,
) -> crate::reference_types::HtsResult<Vec<String>> {
    use crate::reference_types::text;
    use jni::objects::JObjectArray;
    const MT: &str = "java/lang/invoke/MethodType";
    const MH: &str = "java/lang/invoke/MethodHandles";
    let lookup = env
        .call_static_method(
            MH,
            "publicLookup",
            "()Ljava/lang/invoke/MethodHandles$Lookup;",
            &[],
        )?
        .l()?;
    let sink = env.new_object("java/util/concurrent/atomic/AtomicReference", "()V", &[])?;
    let thread = env
        .call_static_method(
            "java/lang/Thread",
            "currentThread",
            "()Ljava/lang/Thread;",
            &[],
        )?
        .l()?;
    let array = env.find_class("[Ljava/lang/StackTraceElement;")?;
    let void = env
        .get_static_field("java/lang/Void", "TYPE", "Ljava/lang/Class;")?
        .l()?;
    let object = env.find_class("java/lang/Object")?;
    let reader_type = env
        .call_static_method(
            MT,
            "methodType",
            "(Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
            &[(&array).into()],
        )?
        .l()?;
    let setter_type = env
        .call_static_method(
            MT,
            "methodType",
            "(Ljava/lang/Class;Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
            &[(&void).into(), (&object).into()],
        )?
        .l()?;
    let typed_setter = env
        .call_static_method(
            MT,
            "methodType",
            "(Ljava/lang/Class;Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
            &[(&void).into(), (&array).into()],
        )?
        .l()?;
    let bind = |env: &mut JNIEnv<'_>,
                cls: &str,
                name: &str,
                ty: &JObject,
                target: &JObject|
     -> crate::reference_types::HtsResult<jni::objects::GlobalRef> {
        let cls = env.find_class(cls)?;
        let name = env.new_string(name)?;
        let unbound=env.call_method(&lookup,"findVirtual","(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",&[(&cls).into(),(&name).into(),ty.into()])?.l()?;
        let bound = env
            .call_method(
                unbound,
                "bindTo",
                "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
                &[target.into()],
            )?
            .l()?;
        Ok(env.new_global_ref(bound)?)
    };
    let capture = bind(
        env,
        "java/lang/Thread",
        "getStackTrace",
        &reader_type,
        &thread,
    )?;
    let setter = bind(
        env,
        "java/util/concurrent/atomic/AtomicReference",
        "set",
        &setter_type,
        &sink,
    )?;
    let setter = env
        .call_method(
            setter.as_obj(),
            "asType",
            "(Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",
            &[(&typed_setter).into()],
        )?
        .l()?;
    let combined=env.call_static_method(MH,"collectArguments","(Ljava/lang/invoke/MethodHandle;ILjava/lang/invoke/MethodHandle;)Ljava/lang/invoke/MethodHandle;",&[(&setter).into(),0.into(),capture.as_obj().into()])?.l()?;
    let inputs = env.new_object_array(1, "java/lang/Class", &object)?;
    let action = env
        .call_static_method(
            MH,
            "dropArguments",
            "(Ljava/lang/invoke/MethodHandle;I[Ljava/lang/Class;)Ljava/lang/invoke/MethodHandle;",
            &[(&combined).into(), 0.into(), (&inputs).into()],
        )?
        .l()?;
    let consumer = env.find_class("java/util/function/Consumer")?;
    let action = env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
            &[(&consumer).into(), (&action).into()],
        )?
        .l()?;
    let records = env
        .call_static_method(
            "java/util/Collections",
            "singletonList",
            "(Ljava/lang/Object;)Ljava/util/List;",
            &[record.into()],
        )?
        .l()?;
    let e = env
        .call_static_method(
            "java/util/Collections",
            "enumeration",
            "(Ljava/util/Collection;)Ljava/util/Enumeration;",
            &[(&records).into()],
        )?
        .l()?;
    let it = env
        .call_method(e, "asIterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let spliterator = env
        .call_static_method(
            "java/util/Spliterators",
            "spliteratorUnknownSize",
            "(Ljava/util/Iterator;I)Ljava/util/Spliterator;",
            &[(&it).into(), 0.into()],
        )?
        .l()?;
    let stream = env
        .call_static_method(
            "java/util/stream/StreamSupport",
            "stream",
            "(Ljava/util/Spliterator;Z)Ljava/util/stream/Stream;",
            &[(&spliterator).into(), false.into()],
        )?
        .l()?;
    let identity = env
        .call_static_method(
            "java/util/function/Function",
            "identity",
            "()Ljava/util/function/Function;",
            &[],
        )?
        .l()?;
    let matches = env
        .call_static_method(
            "java/util/function/Predicate",
            "isEqual",
            "(Ljava/lang/Object;)Ljava/util/function/Predicate;",
            &[record.into()],
        )?
        .l()?;
    let mapped = env
        .call_method(
            stream,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?;
    let filtered = env
        .call_method(
            mapped,
            "filter",
            "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
            &[(&matches).into()],
        )?
        .l()?;
    let mapped = env
        .call_method(
            filtered,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?;
    env.call_method(
        mapped,
        "forEach",
        "(Ljava/util/function/Consumer;)V",
        &[(&action).into()],
    )?;
    let stack = JObjectArray::from(
        env.call_method(sink, "get", "()Ljava/lang/Object;", &[])?
            .l()?,
    );
    let mut frames = Vec::new();
    for i in 0..env.get_array_length(&stack)? {
        let frame = env.get_object_array_element(&stack, i)?;
        let owner = text(env, &frame, "getClassName")?;
        if frames.is_empty() && !owner.starts_with("java.util.stream.") {
            continue;
        }
        let last = owner == "java.util.stream.ReferencePipeline"
            && text(env, &frame, "getMethodName")? == "forEach";
        frames.push(text(env, &frame, "toString")?);
        if last {
            break;
        }
    }
    Ok(frames)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) mod writer_arguments {
    use crate::{
        command_line_program::{self, Argument, Cardinality},
        gatk_tool::{self, WriterArguments},
        interval_filtering_vcf_writer::Mode,
        reference_types::{dictionary, pending, text, Failure, HtsResult},
        variant_walker::arguments,
    };
    use jni::{
        objects::{GlobalRef, JObject},
        JNIEnv,
    };
    use std::collections::BTreeMap;
    // The common GATK fields retain their Java declaration order because Barclay uses
    // it when rendering explicit options, then the unspecified non-null defaults.
    #[derive(Clone, Copy)]
    pub(crate) struct HeaderArgument {
        field: Argument,
        default: Option<&'static str>,
        plugin: Option<&'static str>,
    }
    pub(crate) const fn field(
        name: &'static str,
        short: &'static str,
        kind: &'static str,
        many: bool,
        default: Option<&'static str>,
        plugin: Option<&'static str>,
    ) -> HeaderArgument {
        HeaderArgument {
            field: arguments::arg(
                name,
                short,
                kind,
                if many {
                    Cardinality::ManyOptional
                } else {
                    Cardinality::Optional
                },
            ),
            default,
            plugin,
        }
    }
    pub(crate) const fn required_field(name: &'static str, short: &'static str, kind: &'static str) -> HeaderArgument {
        let mut arg = field(name, short, kind, false, None, None);
        arg.field.cardinality = Cardinality::Required;
        arg
    }
    pub(crate) const fn required_collection(name: &'static str, short: &'static str, kind: &'static str) -> HeaderArgument {
        let mut arg = field(name,short,kind,true,None,None);
        arg.field.cardinality = Cardinality::ManyRequired;
        arg
    }
    const COMMON: &[HeaderArgument] = &[
        field("variant", "V", "GATKPath", false, None, None),
        field("variant-output-filtering", "", "Mode", false, None, None),
        field("intervals", "L", "String", true, None, None),
        field("exclude-intervals", "XL", "String", true, None, None),
        field(
            "interval-set-rule",
            "isr",
            "IntervalSetRule",
            false,
            Some("UNION"),
            None,
        ),
        field("interval-padding", "ip", "Integer", false, Some("0"), None),
        field(
            "interval-exclusion-padding",
            "ixp",
            "Integer",
            false,
            Some("0"),
            None,
        ),
        field(
            "interval-merging-rule",
            "imr",
            "IntervalMergingRule",
            false,
            Some("ALL"),
            None,
        ),
        field("input", "I", "GATKPath", true, None, None),
        field(
            "read-validation-stringency",
            "VS",
            "ValidationStringency",
            false,
            Some("SILENT"),
            None,
        ),
        field("read-index", "read-index", "GATKPath", true, None, None),
        field("reference", "R", "GATKPath", false, None, None),
        field(
            "sequence-dictionary",
            "sequence-dictionary",
            "GATKPath",
            false,
            None,
            None,
        ),
        field(
            "seconds-between-progress-updates",
            "seconds-between-progress-updates",
            "Double",
            false,
            Some("10.0"),
            None,
        ),
        field(
            "disable-sequence-dictionary-validation",
            "disable-sequence-dictionary-validation",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "create-output-bam-index",
            "OBI",
            "Boolean",
            false,
            Some("true"),
            None,
        ),
        field(
            "create-output-bam-md5",
            "OBM",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "output-cram-version",
            "",
            "String",
            false,
            Some("3.1"),
            None,
        ),
        field(
            "create-output-variant-index",
            "OVI",
            "Boolean",
            false,
            Some("true"),
            None,
        ),
        field(
            "create-output-variant-md5",
            "OVM",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "max-variants-per-shard",
            "",
            "Integer",
            false,
            Some("0"),
            None,
        ),
        field("lenient", "LE", "Boolean", false, Some("false"), None),
        field(
            "add-output-sam-program-record",
            "add-output-sam-program-record",
            "Boolean",
            false,
            Some("true"),
            None,
        ),
        field(
            "add-output-vcf-command-line",
            "add-output-vcf-command-line",
            "Boolean",
            false,
            Some("true"),
            None,
        ),
        field(
            "cloud-prefetch-buffer",
            "CPB",
            "Integer",
            false,
            Some("40"),
            None,
        ),
        field(
            "cloud-index-prefetch-buffer",
            "CIPB",
            "Integer",
            false,
            Some("-1"),
            None,
        ),
        field(
            "disable-bam-index-caching",
            "DBIC",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "sites-only-vcf-output",
            "",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field("tmp-dir", "", "GATKPath", false, None, None),
        field("help", "h", "Boolean", false, Some("false"), None),
        field("version", "", "Boolean", false, Some("false"), None),
        field("arguments_file", "", "File", true, None, None),
        field(
            "showHidden",
            "showHidden",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "verbosity",
            "verbosity",
            "LogLevel",
            false,
            Some("INFO"),
            None,
        ),
        field("QUIET", "", "Boolean", false, Some("false"), None),
        field(
            "use-jdk-deflater",
            "jdk-deflater",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "use-jdk-inflater",
            "jdk-inflater",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "gcs-max-retries",
            "gcs-retries",
            "Integer",
            false,
            Some("20"),
            None,
        ),
        field(
            "gcs-project-for-requester-pays",
            "",
            "String",
            false,
            Some(""),
            None,
        ),
        field("gatk-config-file", "", "String", false, None, None),
        field("read-filter", "RF", "String", true, None, None),
        field("inverted-read-filter", "XRF", "String", true, None, None),
        field("disable-read-filter", "DF", "String", true, None, None),
        field(
            "disable-tool-default-read-filters",
            "disable-tool-default-read-filters",
            "Boolean",
            false,
            Some("false"),
            None,
        ),
        field(
            "ambig-filter-frac",
            "",
            "Double",
            false,
            Some("0.05"),
            Some("AmbiguousBaseReadFilter"),
        ),
        field(
            "ambig-filter-bases",
            "",
            "Integer",
            false,
            None,
            Some("AmbiguousBaseReadFilter"),
        ),
        field(
            "read-filter-expression",
            "",
            "String",
            true,
            None,
            Some("JexlExpressionReadTagValueFilter"),
        ),
        field(
            "mate-too-distant-length",
            "",
            "Integer",
            false,
            Some("1000"),
            Some("MateDistantReadFilter"),
        ),
        field(
            "library",
            "library",
            "String",
            true,
            None,
            Some("LibraryReadFilter"),
        ),
        field(
            "keep-reverse-strand-only",
            "",
            "Boolean",
            false,
            None,
            Some("ReadStrandFilter"),
        ),
        field(
            "minimum-mapping-quality",
            "",
            "Integer",
            false,
            Some("10"),
            Some("MappingQualityReadFilter"),
        ),
        field(
            "maximum-mapping-quality",
            "",
            "Integer",
            false,
            None,
            Some("MappingQualityReadFilter"),
        ),
        field(
            "filter-too-short",
            "",
            "Integer",
            false,
            Some("30"),
            Some("OverclippedReadFilter"),
        ),
        field(
            "dont-require-soft-clips-both-ends",
            "",
            "Boolean",
            false,
            Some("false"),
            Some("OverclippedReadFilter"),
        ),
        field(
            "max-clipped-bases",
            "",
            "Integer",
            false,
            Some("1000"),
            Some("ExcessiveEndClippedReadFilter"),
        ),
        field(
            "keep-intervals",
            "",
            "String",
            true,
            None,
            Some("IntervalOverlapReadFilter"),
        ),
        field(
            "black-listed-lanes",
            "",
            "String",
            true,
            None,
            Some("PlatformUnitReadFilter"),
        ),
        field(
            "keep-read-group",
            "",
            "String",
            false,
            None,
            Some("ReadGroupReadFilter"),
        ),
        field(
            "read-group-black-list",
            "",
            "String",
            true,
            None,
            Some("ReadGroupBlackListReadFilter"),
        ),
        field(
            "max-soft-clipped-ratio",
            "",
            "Double",
            false,
            None,
            Some("SoftClippedReadFilter"),
        ),
        field(
            "max-soft-clipped-leading-trailing-ratio",
            "",
            "Double",
            false,
            None,
            Some("SoftClippedReadFilter"),
        ),
        field(
            "max-fragment-length",
            "",
            "Integer",
            false,
            Some("1000000"),
            Some("FragmentLengthReadFilter"),
        ),
        field(
            "min-fragment-length",
            "",
            "Integer",
            false,
            Some("0"),
            Some("FragmentLengthReadFilter"),
        ),
        field(
            "read-name",
            "",
            "String",
            true,
            None,
            Some("ReadNameReadFilter"),
        ),
        field(
            "sample",
            "sample",
            "String",
            true,
            None,
            Some("SampleReadFilter"),
        ),
        field(
            "read-filter-tag",
            "",
            "String",
            false,
            None,
            Some("ReadTagValueFilter"),
        ),
        field(
            "read-filter-tag-comp",
            "",
            "Float",
            false,
            Some("0.0"),
            Some("ReadTagValueFilter"),
        ),
        field(
            "read-filter-tag-op",
            "",
            "Operator",
            false,
            Some("EQUAL"),
            Some("ReadTagValueFilter"),
        ),
        field(
            "max-read-length",
            "",
            "Integer",
            false,
            None,
            Some("ReadLengthReadFilter"),
        ),
        field(
            "min-read-length",
            "",
            "Integer",
            false,
            Some("1"),
            Some("ReadLengthReadFilter"),
        ),
        field(
            "platform-filter-name",
            "",
            "String",
            true,
            None,
            Some("PlatformReadFilter"),
        ),
        field(
            "read-filter-max-hmer",
            "",
            "Integer",
            false,
            Some("12"),
            Some("FlowBasedTPAttributeValidReadFilter"),
        ),
    ];

    #[derive(Default)]
    pub(crate) struct Parsed {
        values: BTreeMap<&'static str, Vec<String>>,
        tags: BTreeMap<&'static str, Vec<Option<String>>>,
        collection_display: BTreeMap<&'static str,Vec<String>>,
    }
    impl Parsed {
        pub(crate) fn one(&self, k: &str) -> Option<&str> {
            self.values.get(k)?.first().map(String::as_str)
        }
        pub(crate) fn tag(&self,name:&str,index:usize)->Option<&str> {
            self.tags.get(name)?.get(index)?.as_deref()
        }
        pub(crate) fn collection(&self,name:&str)->Option<&[String]> {self.values.get(name).map(Vec::as_slice)}
        pub(crate) fn all(&self, k: &str) -> &[String] {
            self.values.get(k).map(Vec::as_slice).unwrap_or_default()
        }
        pub(crate) fn boolean(&self, k: &str, default: bool) -> bool {
            self.one(k)
                .map_or(default, |v| v.eq_ignore_ascii_case("true"))
        }
        pub(crate) fn integer(&self, env: &mut JNIEnv, k: &str) -> HtsResult<Option<i32>> {
            self.one(k)
                .map(|s| arguments::integer(env, k, s))
                .transpose()
        }
        pub(crate) fn path(&self, env: &mut JNIEnv, k: &str) -> HtsResult<Option<GlobalRef>> {
            self.one(k)
                .map(|s| {
                    let value = crate::gatk_path::parse(
                        env,
                        k,
                        s,
                        self.tags
                            .get(k)
                            .and_then(|v| v.first())
                            .and_then(Option::as_deref),
                    )?;
                    Ok(env.new_global_ref(value)?)
                })
                .transpose()
        }
        fn command_line(
            &self,
            env: &mut JNIEnv,
            config: &crate::gatk_config::GATKConfig,
            enabled: &[String],
            tool: &str,
            schema: &[HeaderArgument],
        ) -> HtsResult<String> {
            let mut tokens = vec![tool.to_owned()];
            for explicit in [true, false] {
                for meta in schema {
                    if meta.plugin.is_some_and(|p| !enabled.iter().any(|e| e == p)) {
                        continue;
                    }
                    let name = meta.field.name;
                    if explicit != self.values.contains_key(name) {
                        continue;
                    }
                    if let Some(items)=self.collection_display.get(name) {tokens.extend(items.iter().cloned());continue;}
                    let default = match name {
                        "cloud-prefetch-buffer" => Some(config.get("cloudPrefetchBuffer")),
                        "cloud-index-prefetch-buffer" => {
                            Some(config.get("cloudIndexPrefetchBuffer"))
                        }
                        "gcs-max-retries" => Some(config.get("gcsMaxRetries")),
                        "gcs-project-for-requester-pays" => {
                            Some(config.gcsProjectForRequesterPays())
                        }
                        _ => meta.default,
                    };
                    let values = self
                        .values
                        .get(name)
                        .map(|v| v.iter().map(String::as_str).collect::<Vec<_>>())
                        .unwrap_or_else(|| default.into_iter().collect());
                    for (i, value) in values.into_iter().enumerate() {
                        let tag = self
                            .tags
                            .get(name)
                            .and_then(|v| v.get(i))
                            .and_then(Option::as_deref);
                        let feature_path=if meta.field.kind=="FeatureInput" {
                            Some(crate::feature_input::FeatureInput::from_argument(value, tag).toString(env)?)
                        }else{None};
                        if let Some(tag) = tag {
                            let argument = crate::gatk_path::parse(env, name, value, Some(tag))?;
                            let key = env.new_string(name)?;
                            let option=env.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser","getDisplayString","(Ljava/lang/String;Lorg/broadinstitute/barclay/argparser/TaggedArgument;)Ljava/lang/String;",&[(&key).into(),(&argument).into()])?.l()?;
                            tokens.extend([
                                format!("--{}", text(env, &option, "toString")?),
                                match &feature_path {Some(path)=>path.clone(),None=>text(env,&argument,"toString")?},
                            ]);
                        } else {
                            tokens.extend([format!("--{name}"), feature_path.unwrap_or_else(||value.to_owned())]);
                        }
                    }
                }
            }
            Ok(tokens.join(" "))
        }
    }

    pub(crate) struct WriterTraversal<'a, 'j> {
        pub options: &'a arguments::VariantArguments,
        pub parsed: &'a Parsed,
        pub reads: Option<(GlobalRef, bool)>,
        pub master: Option<GlobalRef>,
        pub reference_dictionary: &'a JObject<'j>,
        pub settings: WriterArguments,
        pub progress: crate::progress_meter::ProgressMeter,
        pub command: String,
        pub mode: Mode,
    }
    impl WriterTraversal<'_, '_> {
        pub(crate) fn read_filter_summary(&self) -> String {
            let mut names = Vec::new();
            if self.reads.is_some() {
                let disabled = self.parsed.all("disable-read-filter");
                if !self.parsed.boolean("disable-tool-default-read-filters",false) && !disabled.iter().any(|n|n=="WellformedReadFilter") {
                    names.push("WellformedReadFilter".to_owned());
                }
                for n in self.parsed.all("read-filter") {
                    if !names.contains(n) { names.push(n.clone()); }
                }
                names.extend(self.parsed.all("inverted-read-filter").iter().map(|n|format!("NOT {n}")));
            }
            if names.is_empty() { names.push("AllowAllReadsReadFilter".to_owned()); }
            let mut summary=names.iter().map(|n|format!("0 read(s) filtered by: {n} \n")).collect::<String>();
            if names.len()>1 {summary.push_str("0 total reads filtered out of 0 reads processed");}
            summary
        }
    }
    enum TraversalKind {
        VariantWriter,
        OptionalText,
        NonDriving,
    }

    pub(crate) fn run_with_optional_text_output(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
        tool_name: &str,
        owner: &str,
        run: impl FnOnce(&mut JNIEnv, WriterTraversal<'_, '_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let output = field("output", "O", "GATKPath", false, None, None);
        run_scoped(env, args, conditional, TraversalKind::OptionalText, tool_name, owner, &[output], run)
    }

    pub(crate) fn run(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
        tool_name: &str,
        owner: &str,
        specific: &[HeaderArgument],
        run: impl FnOnce(&mut JNIEnv, WriterTraversal<'_, '_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        run_scoped(env, args, conditional, TraversalKind::VariantWriter, tool_name, owner, specific, run)
    }
    pub(crate) fn run_non_driving(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
        tool_name: &str,
        owner: &str,
        specific: &[HeaderArgument],
        run: impl FnOnce(&mut JNIEnv, WriterTraversal<'_, '_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        run_scoped(env, args, conditional, TraversalKind::NonDriving, tool_name, owner, specific, run)
    }
    #[allow(clippy::too_many_arguments)]
    fn run_scoped(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        conditional: &mut bool,
        kind: TraversalKind,
        tool_name: &str,
        owner: &str,
        specific: &[HeaderArgument],
        run: impl FnOnce(&mut JNIEnv, WriterTraversal<'_, '_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        use crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor;
        use crate::reference_types::{hts_path, nio};
        let raw = command_line_program::platformArguments(env, args)?;
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        crate::logging_utils::initialize(env)?;
        let discovered = config.discoveredReadFilters();
        let driving = !matches!(kind, TraversalKind::NonDriving);
        let schema: Vec<_> = specific.iter().chain(COMMON).filter(|m| driving || !matches!(m.field.name,"variant"|"variant-output-filtering")).copied().collect();
        let fields: Vec<Argument> = schema
            .iter()
            .filter(|m| m.plugin.is_none_or(|p| discovered.contains(&p)))
            .map(|m| {
                gatk_tool::cli::ARGUMENTS
                    .iter()
                    .find(|f| {
                        f.name == m.field.name
                            && matches!(f.cardinality, Cardinality::ReadFilter(_))
                    })
                    .copied()
                    .unwrap_or(m.field)
            })
            .collect();
        let mut filters = GATKReadFilterPluginDescriptor {
            discovered,
            ..Default::default()
        };
        let mut parsed = Parsed::default();
        let mut seconds = 10.0;
        let Some(mut options) = arguments::parse_fields(
            env,
            tool_name,
            args,
            conditional,
            &fields,
            |env, f, vs, _tag| {
                let mut canonical = vs.to_vec();
                for v in &mut canonical {
                    match f.kind{
                "IntervalListScatterMode"=>{crate::split_intervals::validate_mode(env,v)?;}
                "Integer" if f.name=="interval-file-num-digits"=>{
                    let n=arguments::integer(env,f.name,v)?;
                    if n<1 {return Err(command_line_program::ArgumentExceptionSite::OutOfRange.error(Failure(1,format!("Argument {} has a bad value: {n}. minimum allowed value 1", f.name))));}
                    *v=n.to_string();
                }
                "Boolean"=>*v=v.to_ascii_lowercase(),
                "Integer"=>*v=arguments::integer(env,f.name,v)?.to_string(),
                "Double"|"Float"=>{
                    let raw=env.new_string(&*v)?;
                    let (class,sig)=if f.kind=="Double"{("java/lang/Double","(Ljava/lang/String;)Ljava/lang/Double;")}else{("java/lang/Float","(Ljava/lang/String;)Ljava/lang/Float;")};
                    let boxed=env.call_static_method(class,"valueOf",sig,&[(&raw).into()]).map_err(|err|{
                        if env.exception_check().unwrap_or(false){let _=env.exception_clear();command_line_program::ArgumentExceptionSite::InvalidNumber.error(Failure(1,format!("Argument {} has a bad value: {v}. Failure constructing '{}' from the string '{v}'.",f.name,f.kind)))}else{err.into()}
                    })?.l()?;
                    if f.name=="seconds-between-progress-updates"{seconds=env.call_method(&boxed,"doubleValue","()D",&[])?.d()?;}
                    *v=text(env,&boxed,"toString")?;
                }
                "LogLevel"=>{command_line_program::verbosityValue(env,f,Some(v))?;}
                "ValidationStringency" if !matches!(v.as_str(),"SILENT"|"LENIENT"|"STRICT")=>return Err(command_line_program::ArgumentExceptionSite::InvalidEnum.error(Failure(1,format!("Argument read-validation-stringency has a bad value: {v}. '{v}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} ")))),
                _=>{}
            }
                }
                if let Cardinality::ReadFilter(meta) = f.cardinality {
                    filters.setArgumentValues(env, f, meta, vs.to_vec())?;
                }
                parsed.values.insert(f.name, canonical);
                Ok(!matches!(
                    f.name,
                    "intervals"
                        | "exclude-intervals"
                        | "output"
                        | "reference"
                        | "variant"
                        | "disable-sequence-dictionary-validation"
                        | "interval-padding"
                        | "interval-exclusion-padding"
                        | "interval-set-rule"
                        | "interval-merging-rule"
                ))
            },
        )?
        else {
            return Ok(());
        };
        parsed.tags = std::mem::take(&mut options.path_tags);
        parsed.collection_display=std::mem::take(&mut options.collection_display);
        *conditional = true;
        let max = parsed.integer(env, "max-variants-per-shard")?.unwrap_or(0);
        if max < 0 {
            return Err(command_line_program::ArgumentExceptionSite::OutOfRange.error(Failure(1,format!("Argument max-variants-per-shard has a bad value: {max}. minimum allowed value 0"))));
        }
        filters.validatePluginArgumentValues(env, &fields)?;
        *conditional = false;
        if !matches!(kind, TraversalKind::OptionalText) && !parsed.values.contains_key("output") {
            return Err(
                command_line_program::ArgumentExceptionSite::Missing.error(Failure(
                    1,
                    "Argument output was missing: Argument 'output' is required".into(),
                )),
            );
        }
        for meta in specific {
            if matches!(meta.field.cardinality,Cardinality::ManyRequired) && parsed.all(meta.field.name).is_empty() {
                let name=meta.field.name;
                return Err(command_line_program::ArgumentExceptionSite::Missing.error(Failure(1,format!("Argument {name} was missing: Argument '{name}' is required"))));
            }
            if matches!(meta.field.cardinality, Cardinality::Required) && !parsed.values.contains_key(meta.field.name) {
                let name = meta.field.name;
                return Err(command_line_program::ArgumentExceptionSite::Missing.error(Failure(
                    1, format!("Argument {name} was missing: Argument '{name}' is required"),
                )));
            }
        }
        if driving {
            options.check_required(false).map_err(|e| command_line_program::ArgumentExceptionSite::Missing.error(e))?;
        }
        filters.validateValues(&fields)?;
        let mode = parsed
            .one("variant-output-filtering")
            .map(Mode::from_argument)
            .transpose()?
            .unwrap_or_default();
        let start = command_line_program::now(env)?;
        let verbosity = parsed.one("verbosity").unwrap_or("INFO");
        let quiet = parsed.boolean("QUIET", false);
        crate::logging_utils::setLoggingLevel(env, verbosity)?;
        command_line_program::instanceMainPostParseArgs(
            env,
            owner,
            parsed.one("tmp-dir"),
            parsed.boolean("use-jdk-deflater", false),
            parsed.boolean("use-jdk-inflater", false),
        )?;
        let retries = parsed
            .integer(env, "gcs-max-retries")?
            .unwrap_or_else(|| config.gcsMaxRetries());
        let payer = parsed
            .one("gcs-project-for-requester-pays")
            .or(Some(config.gcsProjectForRequesterPays()));
        crate::bucket_utils::setGlobalNIODefaultOptions(env, retries, payer)?;
        if !quiet {
            if let Err(error) = command_line_program::printStartupMessage(
                env, owner, &start, retries, payer, verbosity, &config,
            ) {
                if !env.exception_check()? {
                    return Err(error);
                }
                let cause = env.exception_occurred()?;
                env.exception_clear()?;
                if !env.is_instance_of(&cause, "java/lang/Exception")? {
                    env.throw(cause)?;
                    return Err(error);
                }
            }
        }
        let execution = (|| -> HtsResult<()> {
            command_line_program::toolInfo(env, owner, "Initializing engine")?;
            let master = parsed
                .one("sequence-dictionary")
                .map(|p| -> HtsResult<_> {
                    let d = gatk_tool::GATKTool::variantMasterDictionary(env, p)?;
                    Ok(env.new_global_ref(d)?)
                })
                .transpose()?;
            let traverse = |env: &mut JNIEnv, reference: &JObject| -> HtsResult<()> {
                let dict = if reference.is_null() {
                    JObject::null()
                } else {
                    dictionary(env, reference)?
                };
                let walk = |env: &mut JNIEnv, reads: Option<(GlobalRef, bool)>| -> HtsResult<()> {
                    let settings = WriterArguments {
                        createOutputVariantIndex: parsed
                            .boolean("create-output-variant-index", true),
                        createOutputVariantMD5: parsed.boolean("create-output-variant-md5", false),
                        outputSitesOnlyVCFs: parsed.boolean("sites-only-vcf-output", false),
                        lenientVCFProcessing: parsed.boolean("lenient", false),
                        addOutputVCFCommandLine: parsed
                            .boolean("add-output-vcf-command-line", true),
                        maxVariantsPerShard: max,
                        ..WriterArguments::default()
                    };
                    let mut progress = crate::progress_meter::ProgressMeter::new(seconds)?;
                    progress.setRecordLabel(if driving {"variants"} else {"records"})?;
                    let command = if matches!(kind, TraversalKind::VariantWriter) && settings.addOutputVCFCommandLine {
                        parsed.command_line(env, &config, &filters.allowed(), tool_name, &schema)?
                    } else {
                        String::new()
                    };
                    run(
                        env,
                        WriterTraversal {
                            options: &options,
                            parsed: &parsed,
                            reads,
                            master,
                            reference_dictionary: &dict,
                            settings,
                            progress,
                            command,
                            mode,
                        },
                    )
                };
                let inputs = parsed.all("input");
                if inputs.is_empty() {
                    return walk(env, None);
                }
                let reference = options
                    .reference
                    .as_deref()
                    .map(|raw| {
                        let h = hts_path(env, raw)?;
                        nio(env, &h)
                    })
                    .transpose()?;
                let sources = gatk_tool::ReadSourceArguments {
                    inputs,
                    indices: parsed.all("read-index"),
                    stringency: parsed.one("read-validation-stringency").or(Some("SILENT")),
                    cache_indices: options.intervals.intervalsSpecified()
                        && !parsed.boolean("disable-bam-index-caching", false),
                    cloud_data: parsed
                        .integer(env, "cloud-prefetch-buffer")?
                        .unwrap_or_else(|| config.cloudPrefetchBuffer()),
                    cloud_index: parsed
                        .integer(env, "cloud-index-prefetch-buffer")?
                        .unwrap_or_else(|| config.cloudIndexPrefetchBuffer()),
                };
                let (source, cram) =
                    gatk_tool::GATKTool::initializeVariantReads(env, &sources, reference.as_ref())?;
                let result = (|| -> HtsResult<()> {
                    let header = source.getHeaderForReads(env)?;
                    let d = dictionary(env, &header)?;
                    let gd = env.new_global_ref(d)?;
                    walk(env, Some((gd, cram)))
                })()
                .map_err(|e| pending(env, e));
                result.and(source.close(env))
            };
            if let Some(raw) = options.reference.as_deref() {
                crate::reference_file_source::with_reference(env, raw, traverse)
            } else {
                traverse(env, &JObject::null())
            }
        })()
        .map_err(|e| pending(env, e));
        let shutdown = command_line_program::toolInfo(env, owner, "Shutting down engine");
        let done = if quiet {
            Ok(())
        } else {
            command_line_program::printCompletion(env, owner, &start)
        };
        execution.and(shutdown).and(done)
    }
}
