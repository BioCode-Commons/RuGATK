//! BaseQualityRankSumTest's read value and key. The inherited statistical test
//! and its formatting remain at their original call sites.

pub fn getReadBaseQuality(quality: Option<i8>) -> Option<f64> {
    quality.map(f64::from)
}

// The original two-argument virtual entry delegates directly to the static
// getter. It shares this Rust implementation while preserving the Java frame.
pub use getReadBaseQuality as getElementForRead;

pub fn fromRead(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
) -> crate::failure::HtsResult<Option<f64>> {
    crate::read_utils_native::getReadBaseQualityAtReferenceCoordinate(read, vc.getStart())
        .map(getReadBaseQuality)
}
