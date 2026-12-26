use super::{snp_eff_util::EffectFunctionalClass, strat::annotation, VC};
const FUNCTIONAL_CLASS_KEY: &str = "SNPEFF_FUNCTIONAL_CLASS";
pub(super) const ALL: [&str; 4] = ["all", "silent", "missense", "nonsense"];

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum FunctionalType {
    Silent,
    Missense,
    Nonsense,
}
impl FunctionalType {
    fn valueOf(value: &str) -> Option<Self> {
        Some(match value {
            "silent" => Self::Silent,
            "missense" => Self::Missense,
            "nonsense" => Self::Nonsense,
            _ => return None,
        })
    }
    fn name(self) -> &'static str {
        ALL[self as usize + 1]
    }
}
fn functionalType(eval: &VC) -> Option<FunctionalType> {
    if eval.hasAttribute("refseq.functionalClass") {
        return FunctionalType::valueOf(&annotation(eval, "refseq.functionalClass")?);
    }
    if eval.hasAttribute("refseq.functionalClass_1") {
        let mut best = None;
        for id in 1.. {
            let key = format!("refseq.functionalClass_{id}");
            if !eval.hasAttribute(&key) {
                break;
            }
            let next = annotation(eval, &key)
                .as_deref()
                .and_then(FunctionalType::valueOf);
            best = best.max(next);
            if best == Some(FunctionalType::Nonsense) {
                break;
            }
        }
        return best;
    }
    let class = EffectFunctionalClass::valueOf(&annotation(eval, FUNCTIONAL_CLASS_KEY)?)?;
    if !class.isHigherPriorityThan(EffectFunctionalClass::NONE) {
        return None;
    }
    Some(match class {
        EffectFunctionalClass::SILENT => FunctionalType::Silent,
        EffectFunctionalClass::MISSENSE => FunctionalType::Missense,
        EffectFunctionalClass::NONSENSE => FunctionalType::Nonsense,
        EffectFunctionalClass::NONE => return None,
    })
}
pub(super) fn getRelevantStates(eval: Option<&VC>) -> [Option<&'static str>; 2] {
    [
        Some(ALL[0]),
        eval.filter(|v| v.isVariant())
            .and_then(functionalType)
            .map(FunctionalType::name),
    ]
}
