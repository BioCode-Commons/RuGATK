//! Fields and annotation defaults of GATKConfig from the pinned release.
/// Values for the declared configuration fields, after OWNER conversion.
/// Lists are stored in the same normalized order used by the option binder.
pub(crate) enum ConfigValue<'a> {
    Integer(i32),
    Boolean(bool),
    Text(&'a str),
    List(&'a str),
}

impl std::fmt::Display for ConfigValue<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Integer(value) => value.fmt(f),
            Self::Boolean(value) => value.fmt(f),
            Self::Text(value) => f.write_str(value),
            Self::List(value) => write!(f, "[{value}]"),
        }
    }
}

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
    pub getter: fn(&GATKConfig) -> ConfigValue<'_>,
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
    pub(crate) fn gatk_stacktrace_on_user_exception(&self) -> bool {
        self.get("gatk_stacktrace_on_user_exception") == "true"
    }
    pub(crate) fn samjdk_use_async_io_read_samtools(&self) -> bool {
        self.get("samjdk.use_async_io_read_samtools") == "true"
    }
    pub(crate) fn samjdk_use_async_io_write_samtools(&self) -> bool {
        self.get("samjdk.use_async_io_write_samtools") == "true"
    }
    pub(crate) fn samjdk_use_async_io_write_tribble(&self) -> bool {
        self.get("samjdk.use_async_io_write_tribble") == "true"
    }
    pub(crate) fn samjdk_compression_level(&self) -> i32 {
        self.integer("samjdk.compression_level")
    }
    pub(crate) fn spark_kryoserializer_buffer_max(&self) -> &str {
        self.get("spark.kryoserializer.buffer.max")
    }
    pub(crate) fn spark_driver_maxResultSize(&self) -> i32 {
        self.integer("spark.driver.maxResultSize")
    }
    pub(crate) fn spark_driver_userClassPathFirst(&self) -> bool {
        self.get("spark.driver.userClassPathFirst") == "true"
    }
    pub(crate) fn spark_io_compression_codec(&self) -> &str {
        self.get("spark.io.compression.codec")
    }
    pub(crate) fn spark_executor_memoryOverhead(&self) -> i32 {
        self.integer("spark.executor.memoryOverhead")
    }
    // Empty compatibility fields only. ConfigFactory rejects runtime options.
    pub(crate) fn spark_driver_extraJavaOptions(&self) -> &str {
        self.get("spark.driver.extraJavaOptions")
    }
    pub(crate) fn spark_executor_extraJavaOptions(&self) -> &str {
        self.get("spark.executor.extraJavaOptions")
    }
    pub(crate) fn codec_packages(&self) -> &str {
        self.get("codec_packages")
    }
    pub(crate) fn annotation_packages(&self) -> &str {
        self.get("annotation_packages")
    }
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
        getter: |config| ConfigValue::Integer(config.gcsMaxRetries()),
        kind: FieldKind::Integer,
        default: "20",
        system: false,
    },
    Field {
        key: "gcsProjectForRequesterPays",
        getter: |config| ConfigValue::Text(config.gcsProjectForRequesterPays()),
        kind: FieldKind::String,
        default: "",
        system: false,
    },
    Field {
        key: "gatk_stacktrace_on_user_exception",
        getter: |config| ConfigValue::Boolean(config.gatk_stacktrace_on_user_exception()),
        kind: FieldKind::Boolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_read_samtools",
        getter: |config| ConfigValue::Boolean(config.samjdk_use_async_io_read_samtools()),
        kind: FieldKind::CustomBoolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_write_samtools",
        getter: |config| ConfigValue::Boolean(config.samjdk_use_async_io_write_samtools()),
        kind: FieldKind::Boolean,
        default: "true",
        system: true,
    },
    Field {
        key: "samjdk.use_async_io_write_tribble",
        getter: |config| ConfigValue::Boolean(config.samjdk_use_async_io_write_tribble()),
        kind: FieldKind::Boolean,
        default: "false",
        system: true,
    },
    Field {
        key: "samjdk.compression_level",
        getter: |config| ConfigValue::Integer(config.samjdk_compression_level()),
        kind: FieldKind::Integer,
        default: "2",
        system: true,
    },
    Field {
        key: "spark.kryoserializer.buffer.max",
        getter: |config| ConfigValue::Text(config.spark_kryoserializer_buffer_max()),
        kind: FieldKind::String,
        default: "512m",
        system: true,
    },
    Field {
        key: "spark.driver.maxResultSize",
        getter: |config| ConfigValue::Integer(config.spark_driver_maxResultSize()),
        kind: FieldKind::Integer,
        default: "0",
        system: true,
    },
    Field {
        key: "spark.driver.userClassPathFirst",
        getter: |config| ConfigValue::Boolean(config.spark_driver_userClassPathFirst()),
        kind: FieldKind::Boolean,
        default: "true",
        system: true,
    },
    Field {
        key: "spark.io.compression.codec",
        getter: |config| ConfigValue::Text(config.spark_io_compression_codec()),
        kind: FieldKind::String,
        default: "lzf",
        system: true,
    },
    Field {
        key: "spark.executor.memoryOverhead",
        getter: |config| ConfigValue::Integer(config.spark_executor_memoryOverhead()),
        kind: FieldKind::Integer,
        default: "600",
        system: true,
    },
    Field {
        key: "spark.driver.extraJavaOptions",
        getter: |config| ConfigValue::Text(config.spark_driver_extraJavaOptions()),
        kind: FieldKind::String,
        default: "",
        system: true,
    },
    Field {
        key: "spark.executor.extraJavaOptions",
        getter: |config| ConfigValue::Text(config.spark_executor_extraJavaOptions()),
        kind: FieldKind::String,
        default: "",
        system: true,
    },
    Field {
        key: "codec_packages",
        getter: |config| ConfigValue::List(config.codec_packages()),
        kind: FieldKind::List,
        default: "htsjdk.variant,htsjdk.tribble,org.broadinstitute.hellbender.utils.codecs",
        system: false,
    },
    Field {
        key: "read_filter_packages",
        getter: |config| ConfigValue::List(config.read_filter_packages()),
        kind: FieldKind::List,
        default: "org.broadinstitute.hellbender.engine.filters",
        system: false,
    },
    Field {
        key: "annotation_packages",
        getter: |config| ConfigValue::List(config.annotation_packages()),
        kind: FieldKind::List,
        default: "org.broadinstitute.hellbender.tools.walkers.annotator",
        system: false,
    },
    Field {
        key: "cloudPrefetchBuffer",
        getter: |config| ConfigValue::Integer(config.cloudPrefetchBuffer()),
        kind: FieldKind::Integer,
        default: "40",
        system: false,
    },
    Field {
        key: "cloudIndexPrefetchBuffer",
        getter: |config| ConfigValue::Integer(config.cloudIndexPrefetchBuffer()),
        kind: FieldKind::Integer,
        default: "-1",
        system: false,
    },
    Field {
        key: "createOutputBamIndex",
        getter: |config| ConfigValue::Boolean(config.createOutputBamIndex()),
        kind: FieldKind::Boolean,
        default: "true",
        system: false,
    },
    Field {
        key: "outputCramVersion",
        getter: |config| ConfigValue::Text(config.outputCramVersion()),
        kind: FieldKind::String,
        default: "3.1",
        system: false,
    },
];

impl GATKConfig {
    #[allow(non_snake_case)]
    pub fn discoveredReadFilters(&self) -> Vec<&'static str> {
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
