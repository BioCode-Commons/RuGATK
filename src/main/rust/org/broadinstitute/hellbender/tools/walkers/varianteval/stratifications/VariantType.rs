use super::{VariantType as Type, VC};
pub(super) fn states() -> Vec<String> {
    [
        Type::NO_VARIATION,
        Type::SNP,
        Type::MNP,
        Type::INDEL,
        Type::SYMBOLIC,
        Type::MIXED,
    ]
    .into_iter()
    .map(|t| t.to_string())
    .collect()
}
pub(super) fn getRelevantStates(eval: Option<&VC>) -> [Option<&str>; 2] {
    [eval.map(|vc| vc.getType().name()), None]
}
