//! Marker for annotations in the standard flow-based group.
pub(crate) struct StandardFlowBasedAnnotation;

impl super::Annotation for StandardFlowBasedAnnotation {
    const NAME: &'static str = stringify!(StandardFlowBasedAnnotation);
}
