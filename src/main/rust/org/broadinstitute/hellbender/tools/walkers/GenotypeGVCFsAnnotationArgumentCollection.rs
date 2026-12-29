//! The extra collection-valued option declared before the inherited options.
#![allow(non_snake_case)]
use crate::{
    default_gatk_variant_annotation_argument_collection::DefaultGATKVariantAnnotationArgumentCollection,
    failure::{Failure, HtsResult},
    gatk_annotation_argument_collection::GATKAnnotationArgumentCollection,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub const KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME: &str =
    "keep-specific-combined-raw-annotation";
pub const KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_SHORT_NAME: &str = "keep-specific-combined";
pub const KEEP_SPECIFIC: ArgumentSpec<'static> = ArgumentSpec::new(
    KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME,
    KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_SHORT_NAME,
    false,
    true,
);

#[derive(Default)]
pub struct GenotypeGVCFsAnnotationArgumentCollection<'a> {
    defaults: DefaultGATKVariantAnnotationArgumentCollection<'a>,
    keepSpecifiedCombined: &'a [String],
}

impl<'a> GenotypeGVCFsAnnotationArgumentCollection<'a> {
    pub fn fromParsed(args: &'a ParsedArguments<'_>) -> Self {
        Self {
            defaults: DefaultGATKVariantAnnotationArgumentCollection::fromParsed(args),
            keepSpecifiedCombined: args.values(KEEP_SPECIFIC.name),
        }
    }

    /// An explicit false still counts as supplied for Barclay mutex checks.
    pub(crate) fn validateMutex(args: &ParsedArguments<'_>) -> HtsResult<()> {
        if args.has("keep-combined-raw-annotations") && args.has(KEEP_SPECIFIC.name) {
            return Err(Failure(1, "Argument 'keep-combined-raw-annotations' cannot be used in conjunction with argument(s) keep-specific-combined-raw-annotation".into()));
        }
        Ok(())
    }

    pub fn getKeepSpecifiedCombinedAnnotationNames(&self) -> &[String] {
        self.keepSpecifiedCombined
    }
}

impl GATKAnnotationArgumentCollection for GenotypeGVCFsAnnotationArgumentCollection<'_> {
    fn getUserEnabledAnnotationNames(&self) -> &[String] {
        self.defaults.getUserEnabledAnnotationNames()
    }
    fn getUserEnabledAnnotationGroups(&self) -> &[String] {
        self.defaults.getUserEnabledAnnotationGroups()
    }
    fn getUserDisabledAnnotationNames(&self) -> &[String] {
        self.defaults.getUserDisabledAnnotationNames()
    }
    fn getDisableToolDefaultAnnotations(&self) -> bool {
        self.defaults.getDisableToolDefaultAnnotations()
    }
    fn getEnableAllAnnotations(&self) -> bool {
        self.defaults.getEnableAllAnnotations()
    }
}
