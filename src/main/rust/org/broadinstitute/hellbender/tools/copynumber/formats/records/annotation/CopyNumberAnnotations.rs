use crate::{
    annotation_key::{AnnotationKey, AnnotationValueType},
    annotation_map::AnnotationValue,
};

fn fraction(value: &AnnotationValue) -> bool {
    matches!(value, AnnotationValue::Double(x) if x.is_nan() || (0.0..=1.0).contains(x))
}

pub const GC_CONTENT: AnnotationKey =
    AnnotationKey::new("GC_CONTENT", AnnotationValueType::Double, fraction);
pub const MAPPABILITY: AnnotationKey =
    AnnotationKey::new("MAPPABILITY", AnnotationValueType::Double, fraction);
pub const SEGMENTAL_DUPLICATION_CONTENT: AnnotationKey = AnnotationKey::new(
    "SEGMENTAL_DUPLICATION_CONTENT",
    AnnotationValueType::Double,
    fraction,
);

/// The canonical order used when reading tab-separated annotations.
pub const ANNOTATIONS: [AnnotationKey; 3] =
    [GC_CONTENT, MAPPABILITY, SEGMENTAL_DUPLICATION_CONTENT];
