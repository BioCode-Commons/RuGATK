//! Scores defined in GATK SmithWatermanAlignmentConstants.

use super::Parameters;

pub const ORIGINAL_DEFAULT: Parameters = Parameters::new(3, -1, -4, -3);
pub const STANDARD_NGS: Parameters = Parameters::new(25, -50, -110, -6);
pub const NEW_SW_PARAMETERS: Parameters = Parameters::new(200, -150, -260, -11);
pub const ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS: Parameters = Parameters::new(10, -15, -30, -5);
