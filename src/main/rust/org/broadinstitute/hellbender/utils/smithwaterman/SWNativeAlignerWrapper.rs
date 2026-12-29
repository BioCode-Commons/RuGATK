//! Reusable workspace and guarded dispatch to the selected Rust implementation.
use super::{
    calculate_cigar, validate, Alignment, CigarElement, Implementation, Operator,
    OverhangStrategy, Parameters, Workspace,
};

impl Workspace {
    pub(crate) fn new(implementation: Implementation) -> Self {
        Self { implementation, ..Self::default() }
    }

    pub(crate) fn align(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<Alignment, &'static str> {
        if !self.implementation.supported() {
            return Err(Implementation::HARDWARE_ERROR);
        }
        if reference.is_empty() || alternate.is_empty() {
            match self.implementation {
                Implementation::JAVA => return Err(
                    "Non-null, non-empty sequences are required for the Smith-Waterman calculation",
                ),
                Implementation::AVX_ENABLED => return Err("Cannot align empty sequences"),
                Implementation::FASTEST_AVAILABLE => {}
            }
        }
        validate(reference, alternate, p)?;
        if matches!(
            strategy,
            OverhangStrategy::SoftClip | OverhangStrategy::Ignore
        ) {
            // Exact matches are rightmost first. Checking both ends keeps
            // the common non-matching window out of a full slice comparison.
            let last = alternate.len() - 1;
            if let Some(offset) = reference
                .windows(alternate.len())
                .rposition(|w| w[0] == alternate[0] && w[last] == alternate[last] && w == alternate)
            {
                return Ok(Alignment {
                    cigar: vec![CigarElement {
                        length: alternate.len(),
                        operator: Operator::Match,
                    }],
                    alignment_offset: offset as i32,
                });
            }
        }
        #[cfg(target_arch = "x86_64")]
        if self.implementation == Implementation::AVX_ENABLED {
            // IntelSmithWaterman 0.9.1 imposes the limits after GATK's
            // SWNativeAlignerWrapper has looked for an exact match.
            if reference.len() > 32_767 || alternate.len() > 32_767 {
                return Err("Sequences exceed maximum length of 32767 bytes");
            }
            if p.match_value > 65_536 {
                return Err("Match value parameter exceed maximum value of 65536");
            }
            // SAFETY: supported() checked AVX and AVX2 before the shortcut.
            return unsafe { self.stripes.align(reference, alternate, p, strategy) };
        }
        #[cfg(target_arch = "x86_64")]
        if self.implementation == Implementation::FASTEST_AVAILABLE
            && strategy == OverhangStrategy::SoftClip
            && reference.len() >= 16
            && alternate.len() >= 16
            && std::is_x86_feature_detected!("avx2")
        {
            // SAFETY: the guarded function requires AVX2. Its array access
            // and integer conversions use safe intrinsics and checked slices.
            return unsafe { self.stripes.align(reference, alternate, p, strategy) };
        }
        let (i, j, _) = self.calculate_matrix::<true>(reference, alternate, p, strategy)?;
        Ok(calculate_cigar(
            |i, j| self.backtrack[(i - 1) * alternate.len() + j - 1],
            alternate.len(),
            i,
            j,
            strategy,
            strategy == OverhangStrategy::Ignore
                && self.implementation == Implementation::FASTEST_AVAILABLE
                && Implementation::AVX_ENABLED.supported(),
        ))
    }
}
