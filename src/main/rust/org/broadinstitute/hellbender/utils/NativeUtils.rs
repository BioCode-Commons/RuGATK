//! Platform checks used by GATK 4.7.0.0's MUMmer distribution selector.
#![allow(non_snake_case)]

pub struct NativeUtils;

impl NativeUtils {
    pub fn runningOnPPCArchitecture() -> bool {
        Self::runningOnArchitecture("ppc64le")
    }

    pub fn runningOn64BitX86Architecture() -> bool {
        Self::runningOnArchitecture("x86_64") || Self::runningOnArchitecture("amd64")
    }

    pub fn runningOnArchitecture(architecture: &str) -> bool {
        Self::osArch() == architecture
    }

    pub fn runningOnMac() -> bool {
        cfg!(target_os = "macos")
    }

    pub fn runningOnLinux() -> bool {
        cfg!(target_os = "linux")
    }

    // SystemUtils.OS_ARCH is the process architecture in Java spelling. In
    // particular, the Linux and macOS x86-64 JDKs use different property values.
    pub(crate) fn osArch() -> &'static str {
        match std::env::consts::ARCH {
            "x86_64" if !Self::runningOnMac() => "amd64",
            "powerpc64" if cfg!(target_endian = "little") => "ppc64le",
            "powerpc64" => "ppc64",
            "powerpc" => "ppc",
            "x86" if Self::runningOnLinux() => "i386",
            arch => arch,
        }
    }

    pub(crate) fn osName() -> &'static str {
        match std::env::consts::OS {
            "macos" => "Mac OS X",
            "linux" => "Linux",
            os => os,
        }
    }
}
