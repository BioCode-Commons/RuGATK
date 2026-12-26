use super::{strat::annotation, HtsResult, VC};
use crate::queryname_sam::exception;
pub(super) const ALL: [&str; 6] = ["1-fold", "2-fold", "3-fold", "4-fold", "6-fold", "all"];

// Distinct bases at each codon position in the original Degeneracy table.
// Preserve the original amino acid labels, including Glu and Gln.
fn degeneracies(aa: &str) -> Option<[usize; 3]> {
    Some(match aa {
        "Ile" => [1, 1, 3],  // ATT ATC ATA
        "Leu" => [2, 1, 4],  // CTT CTC CTA CTG TTA TTG
        "Val" => [1, 1, 4],  // GTT GTC GTA GTG
        "Phe" => [1, 1, 2],  // TTT TTC
        "Met" => [1, 1, 1],  // ATG
        "Cys" => [1, 1, 2],  // TGT TGC
        "Ala" => [1, 1, 4],  // GCT GCC GCA GCG
        "Gly" => [1, 1, 4],  // GGT GGC GGA GGG
        "Pro" => [1, 1, 4],  // CCT CCC CCA CCG
        "Thr" => [1, 1, 4],  // ACT ACC ACA ACG
        "Ser" => [2, 2, 4],  // TCT TCC TCA TCG AGT AGC
        "Tyr" => [1, 1, 2],  // TAT TAC
        "Trp" => [1, 1, 1],  // TGG
        "Glu" => [1, 1, 2],  // CAA CAG
        "Asn" => [1, 1, 2],  // AAT AAC
        "His" => [1, 1, 2],  // CAT CAC
        "Gln" => [1, 1, 2],  // GAA GAG
        "Asp" => [1, 1, 2],  // GAT GAC
        "Lys" => [1, 1, 2],  // AAA AAG
        "Arg" => [2, 1, 4],  // CGT CGC CGA CGG AGA AGG
        "Stop" => [1, 2, 2], // TAA TAG TGA
        _ => return None,
    })
}

fn getFrame(eval: &VC, key: &str) -> HtsResult<i32> {
    eval.getAttributeAsInt(key, 0)
        .map_err(|e| exception(e.className(), e))
}
fn getDegeneracy(eval: &VC) -> HtsResult<Option<&'static str>> {
    let mut aa = None;
    let mut frame = None;
    if eval.hasAttribute("refseq.functionalClass") {
        aa = annotation(eval, "refseq.variantAA");
        frame = Some(getFrame(eval, "refseq.frame")?);
    } else if eval.hasAttribute("refseq.functionalClass_1") {
        // Retain the last frame when a higher-priority annotation omits it.
        // This stratifier compares the raw type, including unrecognized values.
        let mut selected = None;
        for id in 1.. {
            let key = format!("refseq.functionalClass_{id}");
            if !eval.hasAttribute(&key) {
                break;
            }
            let Some(next) = annotation(eval, &key) else {
                continue;
            };
            if match selected.as_deref() {
                None => true,
                Some("silent") => next != "silent",
                Some("missense") => next == "nonsense",
                _ => false,
            } {
                selected = Some(next);
                aa = annotation(eval, &format!("refseq.variantAA_{id}"));
                if aa.is_some() {
                    let key = format!("refseq.frame_{id}");
                    if eval.hasAttribute(&key) {
                        frame = Some(getFrame(eval, &key)?);
                    }
                }
            }
        }
    }
    let (Some(positions), Some(frame)) = (aa.as_deref().and_then(degeneracies), frame) else {
        return Ok(None);
    };
    let n=positions.get(frame as usize).ok_or_else(||exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        "Couldn't find state for null at node org.broadinstitute.hellbender.tools.walkers.varianteval.stratifications.manager.StratNode",
    ))?;
    Ok(Some(ALL[*n - 1]))
}
pub(super) fn getRelevantStates(eval: Option<&VC>) -> HtsResult<[Option<&'static str>; 2]> {
    let state = match eval.filter(|v| v.isVariant()) {
        Some(v) => getDegeneracy(v)?,
        None => None,
    };
    Ok([Some("all"), state])
}
