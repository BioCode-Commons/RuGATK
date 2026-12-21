//! Broad sequencer classes used by NGSPlatform.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SequencerFlowClass {
    DISCRETE,
    FLOW,
    OTHER,
}
