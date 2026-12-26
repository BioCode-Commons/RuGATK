//! PlatformReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use rupicard_jdk::java::lang::j_str::JStr;

    pub(crate) struct PlatformReadFilter(Vec<JStr>);

    impl PlatformReadFilter {
        pub(crate) fn new(names: &[String]) -> Self {
            Self(names.iter().map(|s| JStr::from(s.as_str()).toUpperCase_en_US()).collect())
        }

        pub(crate) fn test(&self, platform: Option<&str>) -> bool {
            let Some(platform) = platform else { return false };
            let upper = JStr::from(platform).toUpperCase_en_US();
            self.0.iter().any(|name| upper.contains(name))
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const PLFilterNames: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "platform-filter-name",
        short: "",
        kind: "String",
        doc: "Platform attribute (PL) to match",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("PlatformReadFilter"),
                member: "PLFilterNames",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: false,
                expand: true,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };
