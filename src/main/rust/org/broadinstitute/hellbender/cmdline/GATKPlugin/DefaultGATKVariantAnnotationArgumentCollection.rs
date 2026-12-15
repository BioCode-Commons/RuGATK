//! The standard GATK variant annotation selection arguments.
#![allow(non_snake_case)]
use crate::command_line_program::{
    Argument,
    Cardinality::{Bool, ManyOptional},
};
use crate::gatk_annotation_argument_collection::GATKAnnotationArgumentCollection;
use crate::variant_walker::arguments::arg;

pub(crate) const ANNOTATION_LONG_NAME: &str = "annotation";
pub(crate) const ANNOTATIONS_TO_EXCLUDE_LONG_NAME: &str = "annotations-to-exclude";
const GROUP: &str = "annotation-group";
const DISABLE: &str = "disable-tool-default-annotations";
const ALL: &str = "enable-all-annotations";
pub(crate) const ARGUMENTS: [Argument; 5] = [
    arg(ANNOTATION_LONG_NAME, "A", "String", ManyOptional),
    arg(
        ANNOTATIONS_TO_EXCLUDE_LONG_NAME,
        "AX",
        "String",
        ManyOptional,
    ),
    arg(GROUP, "G", "String", ManyOptional),
    arg(DISABLE, DISABLE, "Boolean", Bool),
    arg(ALL, "", "Boolean", Bool),
];

#[derive(Default)]
pub struct DefaultGATKVariantAnnotationArgumentCollection {
    annotationsToUse: Vec<String>,
    annotationsToExclude: Vec<String>,
    annotationGroupsToUse: Vec<String>,
    disableToolDefaultAnnotations: bool,
    enableAllAnnotations: bool,
}
impl DefaultGATKVariantAnnotationArgumentCollection {
    pub(crate) fn fromParsed(values: &[(&Argument, Vec<String>)]) -> Self {
        let mut args = Self::default();
        for (field, items) in values {
            let enabled = || {
                items
                    .first()
                    .is_some_and(|v| v.eq_ignore_ascii_case("true"))
            };
            match field.name {
                ANNOTATION_LONG_NAME => args.annotationsToUse.clone_from(items),
                ANNOTATIONS_TO_EXCLUDE_LONG_NAME => args.annotationsToExclude.clone_from(items),
                GROUP => args.annotationGroupsToUse.clone_from(items),
                DISABLE => args.disableToolDefaultAnnotations = enabled(),
                ALL => args.enableAllAnnotations = enabled(),
                _ => {}
            }
        }
        args
    }
}
impl GATKAnnotationArgumentCollection for DefaultGATKVariantAnnotationArgumentCollection {
    fn getUserEnabledAnnotationNames(&self) -> &[String] {
        &self.annotationsToUse
    }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] {
        &self.annotationGroupsToUse
    }
    fn getUserDisabledAnnotationNames(&self) -> &[String] {
        &self.annotationsToExclude
    }
    fn getDisableToolDefaultAnnotations(&self) -> bool {
        self.disableToolDefaultAnnotations
    }
    fn getEnableAllAnnotations(&self) -> bool {
        self.enableAllAnnotations
    }
}
