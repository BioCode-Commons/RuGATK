//! Marker for the Mutect2 defaults.
pub(crate) struct StandardMutectAnnotation;

impl super::Annotation for StandardMutectAnnotation {
    const NAME: &'static str = stringify!(StandardMutectAnnotation);
}
