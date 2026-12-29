//! Native PairHMM settings forwarded to the original GATK nativebindings.

#[derive(Clone, Copy, Debug)]
pub struct PairHMMNativeArgumentCollection {
    pub pairHmmNativeThreads: i32,
    pub useDoublePrecision: bool,
}

impl Default for PairHMMNativeArgumentCollection {
    fn default() -> Self {
        Self {
            pairHmmNativeThreads: 4,
            useDoublePrecision: false,
        }
    }
}
