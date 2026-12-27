//! FuncotatorSegmentArgumentCollection declares no additional options.
//! Keep the inherited state and segment default at this entry point.
use super::{
    base_args::{BaseFuncotatorArgumentCollection, FORMAT_NAMES},
    HtsResult, ParsedArguments,
};

pub(super) struct FuncotatorSegmentArgumentCollection(pub BaseFuncotatorArgumentCollection);
impl FuncotatorSegmentArgumentCollection {
    pub fn parse(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        BaseFuncotatorArgumentCollection::parse(args, "SEG").map(Self)
    }
    pub fn output_index(&self) -> usize {
        FORMAT_NAMES
            .iter()
            .position(|v| *v == self.0.outputFormatType)
            .expect("output type was validated by the argument parser")
    }
}
