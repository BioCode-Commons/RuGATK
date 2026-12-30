//! Program group for internal command-line tests. It is excluded from the public inventory.
#![allow(non_snake_case)]
use crate::help_constants::{DOC_CAT_TEST, DOC_CAT_TEST_SUMMARY};

pub struct TestProgramGroup;

impl TestProgramGroup {
    pub const fn getName() -> &'static str { DOC_CAT_TEST }
    pub const fn getDescription() -> &'static str { DOC_CAT_TEST_SUMMARY }
}

#[cfg(test)]
mod tests {
    use super::TestProgramGroup;
    #[test]
    fn matches_the_internal_group() {
        assert_eq!(TestProgramGroup::getName(), "Test Tools");
        assert_eq!(TestProgramGroup::getDescription(), "Tools for internal test purposes");
    }
}
