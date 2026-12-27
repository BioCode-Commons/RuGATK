//! Fields and annotation defaults of GATKConfig from the pinned release.
pub(crate) enum FieldKind {
    String,
    Boolean,
    CustomBoolean,
    Integer,
    List,
}
pub(crate) struct Field {
    pub key: &'static str,
    pub kind: FieldKind,
    pub default: &'static str,
    pub system: bool,
}
#[derive(Clone)]
pub(crate) struct GATKConfig {
    pub values: std::collections::BTreeMap<&'static str, String>,
}
impl GATKConfig {
    pub fn get(&self, key: &str) -> &str {
        self.values
            .get(key)
            .expect("declared configuration field")
            .as_str()
    }
    pub fn integer(&self, key: &str) -> i32 {
        self.get(key).parse().expect("validated integer")
    }
}
#[allow(non_snake_case)]
impl GATKConfig {
    pub(crate) fn gcsMaxRetries(&self) -> i32 {
        self.integer("gcsMaxRetries")
    }
    pub(crate) fn cloudPrefetchBuffer(&self) -> i32 {
        self.integer("cloudPrefetchBuffer")
    }
    pub(crate) fn cloudIndexPrefetchBuffer(&self) -> i32 {
        self.integer("cloudIndexPrefetchBuffer")
    }
    pub(crate) fn gcsProjectForRequesterPays(&self) -> &str {
        self.get("gcsProjectForRequesterPays")
    }
    pub(crate) fn createOutputBamIndex(&self) -> bool {
        self.get("createOutputBamIndex") == "true"
    }
    pub(crate) fn outputCramVersion(&self) -> &str {
        self.get("outputCramVersion")
    }
    pub(crate) fn read_filter_packages(&self) -> &str {
        self.get("read_filter_packages")
    }
}
/// Method metadata in the order enumerated in the original CLI on the pinned verification JDK.
pub(crate) const FIELDS: &[Field] = &[
    Field {
        key: "gcsMaxRetries",
        kind: FieldKind::Integer,
        default: "20",
        system: false,
    },
    Field {
        key: "gcsProjectForRequesterPays",
        kind: FieldKind::String,
        default: "",
        system: false,
    },
    Field {
        key: "gatk_stacktrace_on_user_exception",
        kind: FieldKind::Boolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_read_samtools",
        kind: FieldKind::CustomBoolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_write_samtools",
        kind: FieldKind::Boolean,
        default: "true",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_write_tribble",
        kind: FieldKind::Boolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.compression_level",
        kind: FieldKind::Integer,
        default: "2",
        system: true,
    },
    Field {
        key: "spark.kryoserializer.buffer.max",
        kind: FieldKind::String,
        default: "512m",
        system: true,
    },
    Field {
        key: "spark.driver.maxResultSize",
        kind: FieldKind::Integer,
        default: "0",
        system: true,
    },
    Field {
        key: "spark.driver.userClassPathFirst",
        kind: FieldKind::Boolean,
        default: "true",
        system: true,
    },
    Field {
        key: "spark.io.compression.codec",
        kind: FieldKind::String,
        default: "lzf",
        system: true,
    },
    Field {
        key: "spark.executor.memoryOverhead",
        kind: FieldKind::Integer,
        default: "600",
        system: true,
    },
    Field {
        key: "spark.driver.extraJavaOptions",
        kind: FieldKind::String,
        default: "",
        system: true,
    },
    Field {
        key: "spark.executor.extraJavaOptions",
        kind: FieldKind::String,
        default: "",
        system: true,
    },
    Field {
        key: "codec_packages",
        kind: FieldKind::List,
        default: "htsjdk.variant,htsjdk.tribble,org.broadinstitute.hellbender.utils.codecs",
        system: false,
    },
    Field {
        key: "read_filter_packages",
        kind: FieldKind::List,
        default: "org.broadinstitute.hellbender.engine.filters",
        system: false,
    },
    Field {
        key: "annotation_packages",
        kind: FieldKind::List,
        default: "org.broadinstitute.hellbender.tools.walkers.annotator",
        system: false,
    },
    Field {
        key: "cloudPrefetchBuffer",
        kind: FieldKind::Integer,
        default: "40",
        system: false,
    },
    Field {
        key: "cloudIndexPrefetchBuffer",
        kind: FieldKind::Integer,
        default: "-1",
        system: false,
    },
    Field {
        key: "createOutputBamIndex",
        kind: FieldKind::Boolean,
        default: "true",
        system: false,
    },
    Field {
        key: "outputCramVersion",
        kind: FieldKind::String,
        default: "3.1",
        system: false,
    },
];

impl GATKConfig {
    #[allow(non_snake_case)]
    pub fn discoveredReadFilters(&self) -> Vec<&'static str> {
        #[cfg(feature = "htsjdk-jni")]
        use crate::read_walker::filter_options::header::NAMES;
        #[cfg(not(feature = "htsjdk-jni"))]
        use crate::read_walker_native::filter_options::NAMES;
        let packages = self
            .read_filter_packages()
            .split(',')
            .map(str::trim)
            .collect::<Vec<_>>();
        NAMES
            .iter()
            .copied()
            .filter(|name| {
                let package = match *name {
                    "FlowBasedTPAttributeSymetricReadFilter"
                    | "FlowBasedTPAttributeValidReadFilter"
                    | "HmerQualitySymetricReadFilter"
                    | "ReadGroupHasFlowOrderReadFilter"
                    | "WellformedFlowBasedReadFilter" => {
                        "org.broadinstitute.hellbender.engine.filters.flow"
                    }
                    _ => "org.broadinstitute.hellbender.engine.filters",
                };
                packages.iter().any(|p| {
                    package == *p
                        || package
                            .strip_prefix(p)
                            .is_some_and(|suffix| suffix.starts_with('.'))
                })
            })
            .collect()
    }
}
