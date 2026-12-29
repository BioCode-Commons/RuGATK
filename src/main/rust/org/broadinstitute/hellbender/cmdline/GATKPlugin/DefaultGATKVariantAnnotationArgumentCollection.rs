//! Standard annotation arguments borrowed from the native Barclay parser.
#![allow(non_snake_case)]
use crate::{
    gatk_annotation_argument_collection::GATKAnnotationArgumentCollection,
    standard_argument_definitions as names,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub const ANNOTATION: Spec<'static> =
    Spec::new(names::ANNOTATION_LONG_NAME, names::ANNOTATION_SHORT_NAME, false, true);
pub const EXCLUDE: Spec<'static> = Spec::new(
    names::ANNOTATIONS_TO_EXCLUDE_LONG_NAME, names::ANNOTATIONS_TO_EXCLUDE_SHORT_NAME, false, true,
);
pub const GROUP: Spec<'static> =
    Spec::new(names::ANNOTATION_GROUP_LONG_NAME, names::ANNOTATION_GROUP_SHORT_NAME, false, true);
pub const DISABLE: Spec<'static> = Spec::new(
    names::DISABLE_TOOL_DEFAULT_ANNOTATIONS, names::DISABLE_TOOL_DEFAULT_ANNOTATIONS, true, false,
);
pub const ALL: Spec<'static> = Spec::new(names::ENABLE_ALL_ANNOTATIONS, "", true, false);

#[derive(Default)]
pub struct DefaultGATKVariantAnnotationArgumentCollection<'a> {
    annotationsToUse: &'a [String],
    annotationsToExclude: &'a [String],
    annotationGroupsToUse: &'a [String],
    disableToolDefaultAnnotations: bool,
    enableAllAnnotations: bool,
}

impl<'a> DefaultGATKVariantAnnotationArgumentCollection<'a> {
    pub fn fromParsed(args: &'a ParsedArguments<'_>) -> Self {
        Self {
            annotationsToUse: args.values(ANNOTATION.name),
            annotationsToExclude: args.values(EXCLUDE.name),
            annotationGroupsToUse: args.values(GROUP.name),
            disableToolDefaultAnnotations: args.get(DISABLE.name) == Some("true"),
            enableAllAnnotations: args.get(ALL.name) == Some("true"),
        }
    }
}

impl GATKAnnotationArgumentCollection for DefaultGATKVariantAnnotationArgumentCollection<'_> {
    fn getUserEnabledAnnotationNames(&self) -> &[String] {
        self.annotationsToUse
    }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] {
        self.annotationGroupsToUse
    }
    fn getUserDisabledAnnotationNames(&self) -> &[String] {
        self.annotationsToExclude
    }
    fn getDisableToolDefaultAnnotations(&self) -> bool {
        self.disableToolDefaultAnnotations
    }
    fn getEnableAllAnnotations(&self) -> bool {
        self.enableAllAnnotations
    }
}
