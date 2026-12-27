//! Marker for the default germline annotation group.
pub(crate) struct StandardAnnotation;

impl super::Annotation for StandardAnnotation {
    const NAME: &'static str = stringify!(StandardAnnotation);
}
