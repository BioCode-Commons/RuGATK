use crate::help_constants::DOC_CAT_EXAMPLE;

// HelpConstants.java, also used to list the HtsgetReader command.
const DOC_CAT_EXAMPLE_SUMMARY: &str = "Example tools that show developers how to implement new tools";

pub struct ExampleProgramGroup;

#[allow(non_snake_case)]
impl ExampleProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_EXAMPLE
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_EXAMPLE_SUMMARY
    }
}
