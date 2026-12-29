//! PlatformReadFilter argument declarations for the GATK read filter descriptor.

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
