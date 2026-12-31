//! Thread count and precision settings for the Rust vector PairHMM.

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

/// The Rust vector kernel uses scoped threads, so it has no separate
/// dependency on an OpenMP runtime. Only automatic selection may fall back.
fn resolve(implementation: &str, has_avx: bool) -> &str {
    match implementation {
        "FASTEST_AVAILABLE" if has_avx => "AVX_LOGLESS_CACHING_OMP",
        "FASTEST_AVAILABLE" => "LOGLESS_CACHING",
        explicit => explicit,
    }
}

pub(crate) fn resolve_implementation(implementation: &str) -> &str {
    resolve(implementation, crate::vector_logless_pairhmm_native::VectorLoglessPairHMM::is_supported())
}

#[cfg(test)]
mod tests {
    use super::resolve;

    #[test]
    fn only_automatic_selection_falls_back_when_avx_is_missing() {
        assert_eq!(resolve("FASTEST_AVAILABLE", true), "AVX_LOGLESS_CACHING_OMP");
        assert_eq!(resolve("FASTEST_AVAILABLE", false), "LOGLESS_CACHING");
        for explicit in ["AVX_LOGLESS_CACHING_OMP", "AVX_LOGLESS_CACHING", "LOGLESS_CACHING", "EXACT", "ORIGINAL", "unknown"] {
            assert_eq!(resolve(explicit, false), explicit);
            assert_eq!(resolve(explicit, true), explicit);
        }
    }
}
