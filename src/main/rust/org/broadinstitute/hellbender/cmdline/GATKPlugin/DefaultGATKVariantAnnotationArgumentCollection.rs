//! The standard GATK variant annotation selection arguments.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::command_line_program::{
    Argument,
    Cardinality::{Bool, ManyOptional},
};
use crate::gatk_annotation_argument_collection::GATKAnnotationArgumentCollection;
#[cfg(feature = "htsjdk-jni")]
use crate::variant_walker::arguments::arg;

pub(crate) const ANNOTATION_LONG_NAME: &str = "annotation";
pub(crate) const ANNOTATIONS_TO_EXCLUDE_LONG_NAME: &str = "annotations-to-exclude";
const GROUP: &str = "annotation-group";
const DISABLE: &str = "disable-tool-default-annotations";
const ALL: &str = "enable-all-annotations";
#[cfg(feature = "htsjdk-jni")]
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
pub struct DefaultGATKVariantAnnotationArgumentCollection<Names = Vec<String>> {
    annotationsToUse: Names,
    annotationsToExclude: Names,
    annotationGroupsToUse: Names,
    disableToolDefaultAnnotations: bool,
    enableAllAnnotations: bool,
}
#[cfg(feature = "jvm-free")]
impl<'a> DefaultGATKVariantAnnotationArgumentCollection<&'a [String]> {
    /// Keep the original order and duplicates for descriptor validation.
    pub fn fromParsed(
        args: &'a rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> Self {
        Self {
            annotationsToUse: args.values(ANNOTATION_LONG_NAME),
            annotationsToExclude: args.values(ANNOTATIONS_TO_EXCLUDE_LONG_NAME),
            annotationGroupsToUse: args.values(GROUP),
            disableToolDefaultAnnotations: args.get(DISABLE) == Some("true"),
            enableAllAnnotations: args.get(ALL) == Some("true"),
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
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
impl<Names: AsRef<[String]>> GATKAnnotationArgumentCollection
    for DefaultGATKVariantAnnotationArgumentCollection<Names>
{
    fn getUserEnabledAnnotationNames(&self) -> &[String] {
        self.annotationsToUse.as_ref()
    }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] {
        self.annotationGroupsToUse.as_ref()
    }
    fn getUserDisabledAnnotationNames(&self) -> &[String] {
        self.annotationsToExclude.as_ref()
    }
    fn getDisableToolDefaultAnnotations(&self) -> bool {
        self.disableToolDefaultAnnotations
    }
    fn getEnableAllAnnotations(&self) -> bool {
        self.enableAllAnnotations
    }
}
