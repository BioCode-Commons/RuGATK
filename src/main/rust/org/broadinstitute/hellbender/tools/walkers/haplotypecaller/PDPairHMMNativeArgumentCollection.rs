//! Native PD settings are independent of the ordinary PairHMM settings.
#![allow(non_snake_case, non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AVXLevel {
    FASTEST_AVAILABLE,
    SCALAR,
    AVX2,
    AVX512,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpenMPSetting {
    FASTEST_AVAILABLE,
    ENABLE,
    DISABLE,
}
pub const THREADS: i32 = 8;
pub const AVX_LEVEL: AVXLevel = AVXLevel::FASTEST_AVAILABLE;
pub const MEMLIMIT: i32 = 1024;
pub const OPEN_MP_SETTING: OpenMPSetting = OpenMPSetting::FASTEST_AVAILABLE;

#[derive(Clone, Copy, Debug)]
pub struct PDPairHMMNativeArgumentCollection {
    pub pairHmmNativeThreads: i32,
    pub avxLevel: AVXLevel,
    pub memoryLimit: i32,
    pub openMP: OpenMPSetting,
}
impl Default for PDPairHMMNativeArgumentCollection {
    fn default() -> Self {
        Self {
            pairHmmNativeThreads: THREADS,
            avxLevel: AVX_LEVEL,
            memoryLimit: MEMLIMIT,
            openMP: OPEN_MP_SETTING,
        }
    }
}
