use super::*;
pub(super) fn getIncompatibleEvaluators() -> [evaluator::Module; 1] {
    [evaluator::Module::VariantSummary]
}

pub(super) fn chromosomes(nEval: usize, merge: bool, n: i32, ploidy: i32) -> HtsResult<usize> {
    let bad = |msg: &str| Failure(1, format!("Argument AlleleCount has a bad value: {msg}"));
    if nEval != 1 && !merge {
        return Err(bad(
            "AlleleCount stratification only works with a single eval vcf",
        ));
    }
    let nchrom = n.wrapping_mul(ploidy);
    if nchrom < 2 {
        return Err(bad(
            "AlleleCount stratification requires an eval vcf with at least one sample",
        ));
    }
    if nchrom > 1_000_000 {
        return Err(Failure(
            69,
            "AlleleCount stratification exceeds one million chromosomes.".into(),
        ));
    }
    Ok(nchrom as usize)
}
pub(super) fn getRelevantStates(eval: &VC, nchrom: i32) -> HtsResult<Option<usize>> {
    let mut ac = 0;
    if eval.isBiallelic() {
        let mle = eval.hasAttribute("MLEAC");
        let key = if mle { "MLEAC" } else { "AC" };
        match eval.getAttributeAsInt(key, 0) {
            Ok(value) => ac = if mle { value.min(nchrom) } else { value },
            Err(e) if e.className() == "java.lang.ClassCastException" => (),
            Err(e) => return Err(crate::queryname_sam::exception(e.className(), e)),
        }
    }
    if ac == 0 && eval.isVariant() {
        for alt in eval.getAlternateAlleles() {
            ac = ac.max(eval.getCalledChrCountForAllele(alt).map_err(user)?);
        }
    }
    if ac > nchrom {
        return Err(user(format!("The AC value ({ac}) at position {}:{} is larger than the number of chromosomes over all samples ({nchrom})",eval.getContig(),eval.getStart())));
    }
    Ok(usize::try_from(ac).ok())
}
