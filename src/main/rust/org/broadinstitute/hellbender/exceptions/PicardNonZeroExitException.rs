//! The non-zero result of a Picard command is carried separately from its GATK process status.
use std::num::NonZeroI32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PicardNonZeroExitException {
    picard_tool_return_code: NonZeroI32,
}

impl PicardNonZeroExitException {
    pub fn new(code: i32) -> Result<Self, &'static str> {
        NonZeroI32::new(code)
            .map(|picard_tool_return_code| Self { picard_tool_return_code })
            .ok_or("Return code must be non-zero")
    }

    #[allow(non_snake_case)]
    pub fn getToolReturnCode(self) -> i32 {
        self.picard_tool_return_code.get()
    }
}
