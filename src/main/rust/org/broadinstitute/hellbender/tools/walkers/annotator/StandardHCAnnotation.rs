//! Marker for the additional HaplotypeCaller defaults.
pub(crate) struct StandardHCAnnotation;

impl super::Annotation for StandardHCAnnotation {
    const NAME: &'static str = stringify!(StandardHCAnnotation);
}
