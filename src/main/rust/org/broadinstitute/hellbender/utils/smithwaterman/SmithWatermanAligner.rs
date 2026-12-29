//! Public Rust alignment API and runtime implementation selection.
use super::{validate, Alignment, Workspace};

#[derive(Clone, Copy, Debug)]
pub struct Parameters {
    pub match_value: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
}

impl Parameters {
    pub const fn new(
        match_value: i32,
        mismatch_penalty: i32,
        gap_open_penalty: i32,
        gap_extend_penalty: i32,
    ) -> Self {
        Self {
            match_value,
            mismatch_penalty,
            gap_open_penalty,
            gap_extend_penalty,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OverhangStrategy {
    SoftClip,
    Ignore,
    Indel,
    LeadingIndel,
}

/// Per-assembler selection. The default keeps the existing automatic Rust
/// dispatch. JAVA and AVX_ENABLED select a kernel for every non-exact match.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Implementation {
    #[default]
    FASTEST_AVAILABLE,
    AVX_ENABLED,
    JAVA,
}

impl Implementation {
    pub const HARDWARE_ERROR: &'static str = "Machine does not support AVX SmithWaterman.";

    pub fn supported(self) -> bool {
        if self != Self::AVX_ENABLED {
            return true;
        }
        #[cfg(target_arch = "x86_64")]
        {
            std::is_x86_feature_detected!("avx") && std::is_x86_feature_detected!("avx2")
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            false
        }
    }

    pub fn align(
        self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<Alignment, &'static str> {
        Workspace::new(self).align(reference, alternate, p, strategy)
    }
}

/// Produces GATK's CIGAR and signed alignment offset.
pub fn align(
    reference: &[u8],
    alternate: &[u8],
    p: Parameters,
    strategy: OverhangStrategy,
) -> Result<Alignment, &'static str> {
    Workspace::default().align(reference, alternate, p, strategy)
}

/// Returns the endpoint score in GATK's dynamic programming matrix.
/// INDEL uses the bottom right corner, LEADING_INDEL uses the right edge,
/// and SOFTCLIP/IGNORE maximize over the bottom and right edges.
pub fn score(
    reference: &[u8],
    alternate: &[u8],
    p: Parameters,
    strategy: OverhangStrategy,
) -> Result<i32, &'static str> {
    validate(reference, alternate, p)?;
    Workspace::default()
        .calculate_matrix::<false>(reference, alternate, p, strategy)
        .map(|(_, _, score)| score)
}
