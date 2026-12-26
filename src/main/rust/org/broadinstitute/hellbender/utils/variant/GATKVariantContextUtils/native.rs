//! Native variant and genotype operations from GATK 4.7.0.0 GATKVariantContextUtils.
#![allow(non_snake_case)]

use crate::{
    alignment_utils::{normalizeSlices, AlignmentError},
    failure::{Failure, HtsResult},
    genotype_assignment_method::GenotypeAssignmentMethod,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, GenotypeLikelihoods, GenotypesContext,
    GenotypesContextError, VariantContext, VariantContextBuilder,
};
use std::collections::HashMap;

const SUM_GL_THRESH_NOCALL: f64 = -0.1;

fn isInformative(gls: &[f64]) -> bool {
    // MathUtils.sum(double[]) starts at positive zero and adds in order.
    gls.iter().fold(0.0, |sum, value| sum + value) < SUM_GL_THRESH_NOCALL
}

fn error(e: GenotypesContextError) -> Failure {
    Failure(
        3,
        match e.getMessage() {
            Some(message) => format!("{}: {message}", e.className()),
            None => e.className().to_owned(),
        },
    )
}

/// Assign calls after subsetAlleles has projected PL and GQ. `best` is the
/// first maximum of the scaled GLs. Return false only when noAD() was called.
/// SAC handling is independent of the result and still runs in the caller.
pub(crate) fn makeGenotypeCall(
    gb: &mut GenotypeBuilder,
    assignmentMethod: GenotypeAssignmentMethod,
    genotypeLikelihoods: Option<&[f64]>,
    best: usize,
    gq: f64,
    allelesToUse: &[Allele],
    originalGT: &Genotype,
) -> HtsResult<bool> {
    use GenotypeAssignmentMethod::{BEST_MATCH_TO_ORIGINAL, PREFER_PLS, USE_PLS_TO_ASSIGN};
    if !matches!(
        assignmentMethod,
        BEST_MATCH_TO_ORIGINAL | PREFER_PLS | USE_PLS_TO_ASSIGN
    ) {
        return Err(Failure(3, format!(
            "java.lang.UnsupportedOperationException: unsupported native genotype assignment method {assignmentMethod:?}"
        )));
    }
    // Assignment uses the original ploidy, even when the caller used a
    // nonzero default to compute the shape of a ploidy-zero sample's PLs.
    let ploidy = originalGT.getPloidy();
    // For the supported assignment modes every later branch replaces GT.
    // Only the early return requires materializing this initial no-call.
    if originalGT.getGQ() == 0
        && originalGT.getDP() == 0
        && (originalGT.isHomRef() || originalGT.isNoCall())
    {
        gb.alleles(vec![Allele::NO_CALL; ploidy as usize]);
        gb.noPL().noDP().noAD().noGQ().noAttributes();
        return Ok(false);
    }

    if assignmentMethod == BEST_MATCH_TO_ORIGINAL {
        if originalGT.hasGQ() && originalGT.getGQ() == 0 {
            let first = match originalGT.getPL() {
                None => 0,
                Some(pl) => *pl.first().ok_or_else(|| Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
                ))?,
            };
            if first == 0 {
                gb.alleles(vec![Allele::NO_CALL; ploidy as usize]);
                return Ok(true);
            }
        }
        gb.alleles(bestMatchToOriginalGT(
            allelesToUse,
            originalGT.getAlleles(),
        )?);
        return Ok(true);
    }

    let Some(gls) =
        genotypeLikelihoods.filter(|gls| assignmentMethod != PREFER_PLS || isInformative(gls))
    else {
        gb.alleles(bestMatchToOriginalGT(
            allelesToUse,
            originalGT.getAlleles(),
        )?);
        return Ok(true);
    };
    if gls.is_empty() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: array may not be empty".into(),
        ));
    }
    let index = i32::try_from(best)
        .map_err(|_| Failure(3, "genotype index exceeds Java int range".into()))?;
    let mut finalAlleles = if ploidy == 2 && allelesToUse.len() == 2 && best < 3 {
        // GenotypeAlleleCounts for two diploid alleles is invariant. Avoid
        // locking and copying the general genotype cache for each sample.
        let (a, b) = [(0, 0), (0, 1), (1, 1)][best];
        vec![allelesToUse[a].clone(), allelesToUse[b].clone()]
    } else {
        let counts = crate::genotypes_cache::get(ploidy, index)
            .map_err(|message| Failure(3, message.into()))?;
        // Expand GenotypeAlleleCounts.asAlleleList directly into the builder's
        // owned vector, retaining Java's distinct validation and indexing errors.
        if counts
            .maximum_allele_index()
            .is_some_and(|i| i as usize > allelesToUse.len())
        {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: the provided alleles to use does not contain an element for the maximum allele".into(),
            ));
        }
        let mut alleles = Vec::with_capacity(ploidy as usize);
        for &(i, copies) in counts.allele_counts() {
            let allele = allelesToUse.get(i as usize).ok_or_else(|| Failure(3, format!(
                "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", allelesToUse.len()
            )))?;
            alleles.extend(std::iter::repeat_n(allele.clone(), copies as usize));
        }
        alleles
    };
    // For a singleton, subsetAlleles retained the old GQ, whereas the call
    // itself uses the likelihood-derived GQ even for this case.
    let gq = if gls.len() == 1 {
        GenotypeLikelihoods::getGQLog10FromLikelihoods(index, Some(gls)).map_err(|e| {
            Failure(
                3,
                match e.getMessage() {
                    Some(message) => format!("{}: {message}", e.className()),
                    None => e.className().to_owned(),
                },
            )
        })?
    } else {
        gq
    };
    if finalAlleles.contains(&Allele::NON_REF_ALLELE) {
        let reference = allelesToUse
            .iter()
            .find(|a| a.isReference())
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?;
        finalAlleles.fill(reference.clone());
        gb.alleles(finalAlleles)
            .PL(vec![0; gls.len()])
            .log10PError(0.0);
    } else {
        if best == 0 && gq > SUM_GL_THRESH_NOCALL {
            finalAlleles.fill(Allele::NO_CALL);
        }
        gb.alleles(finalAlleles);
    }
    if allelesToUse.len() > 1 {
        gb.log10PError(gq);
    }
    Ok(true)
}

fn bestMatchToOriginalGT(allelesToUse: &[Allele], originalGT: &[Allele]) -> HtsResult<Vec<Allele>> {
    let reference = allelesToUse.first().ok_or_else(|| {
        Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        )
    })?;
    Ok(originalGT
        .iter()
        .map(|a| {
            if allelesToUse.contains(a) || a.isNoCall() {
                a.clone()
            } else {
                reference.clone()
            }
        })
        .collect())
}

pub fn determineReferenceAllele(
    vcs: &[VariantContext],
    start: Option<i32>,
) -> HtsResult<Option<&Allele>> {
    let mut selected: Option<&Allele> = None;
    for vc in vcs {
        if start.is_some_and(|pos| pos != vc.getStart()) {
            continue;
        }
        let allele = vc.getReference();
        match selected {
            Some(old) if old.length() == allele.length() && old != allele => {
                return Err(Failure(3, format!(
                    "java.lang.IllegalStateException: The provided variant file(s) have inconsistent references for the same position(s) at {}:{}, {old} vs. {allele}",
                    vc.getContig(), vc.getStart()
                )));
            }
            Some(old) if old.length() >= allele.length() => (),
            _ => selected = Some(allele),
        }
    }
    Ok(selected)
}

fn isSpanningDeletion(alt: &Allele) -> bool {
    // GATKVCFConstants.isSpanningDeletion accepts both spellings. ALT
    // alleles are non-reference, so the old symbolic form compares by bytes.
    alt == &Allele::SPAN_DEL || alt.getDisplayBases() == b"<*:DEL>"
}

pub fn isSpanningDeletionOnly(vc: &VariantContext) -> bool {
    matches!(vc.getAlternateAlleles(), [alt] if isSpanningDeletion(alt))
}

pub fn isProperlyPolymorphic(vc: &VariantContext) -> HtsResult<bool> {
    let alts = vc.getAlternateAlleles();
    let Some(first) = alts.first() else {
        return Ok(false);
    };
    let spanning = isSpanningDeletion(first);
    if vc.isBiallelic() {
        return Ok(!(spanning || vc.isSymbolic()));
    }
    // Java only inspects the first two ALTs, even if more follow.
    Ok(!(spanning && alts[1] == Allele::NON_REF_ALLELE))
}

/// Return reference calls in the original genotype iteration order.
/// `None` means Java returned the original empty context. Leave the VC's
/// genotypes untouched in that case, including any pending lazy decoder.
pub fn subsetToRefOnly(
    vc: &VariantContext,
    defaultPloidy: i32,
) -> HtsResult<Option<GenotypesContext>> {
    if defaultPloidy < 1 {
        return Err(Failure(
            3,
            format!(
            "java.lang.IllegalArgumentException: defaultPloidy must be >= 1 but got {defaultPloidy}"
        ),
        ));
    }
    let oldGTs = vc.getGenotypes();
    if oldGTs.isEmpty() {
        return Ok(None);
    }
    let mut newGTs = GenotypesContext::withCapacity(oldGTs.size()).map_err(error)?;
    let reference = vc.getReference();
    let mut diploid = GenotypeBuilder::new();
    diploid.alleles([reference.clone(), reference.clone()]);
    for g in oldGTs.iterator().map_err(error)? {
        let gPloidy = match g.getPloidy() {
            0 => defaultPloidy,
            p => p,
        };
        let mut other;
        let gb = if gPloidy == 2 {
            &mut diploid
        } else {
            other = GenotypeBuilder::new();
            other.alleles(vec![reference.clone(); gPloidy as usize])
        };
        // make() shares the immutable allele list. Overwrite all three
        // per-sample fields, including the builder's absent DP/GQ value (-1).
        gb.nameOptional(g.getSampleName())
            .DP(g.getDP())
            .GQ(g.getGQ());
        newGTs.add(gb.make()).map_err(error)?;
    }
    Ok(Some(newGTs))
}

pub fn reverseTrimAlleles(inputVC: VariantContext) -> HtsResult<VariantContext> {
    trimAlleles(inputVC, false, true)
}

pub fn trimAlleles(
    inputVC: VariantContext,
    trimForward: bool,
    trimReverse: bool,
) -> HtsResult<VariantContext> {
    let original = inputVC.getAlleles();
    if original.len() <= 1
        || original
            .iter()
            .any(|a| a.length() == 1 && a != &Allele::SPAN_DEL)
    {
        return Ok(inputVC);
    }

    // The two directions interact during normalization. Only apply the
    // requested directions after restoring the anchor of an empty range.
    let mut sequences = Vec::with_capacity(original.len());
    let mut ranges = Vec::with_capacity(original.len());
    for a in original {
        if !a.isSymbolic() && a != &Allele::SPAN_DEL {
            sequences.push(a.getBases());
            ranges.push(0..a.length());
        }
    }
    let (left, endTrim) = normalizeSlices(&sequences, &mut ranges, 0, true).map_err(|e| {
        let class = match &e {
            AlignmentError::IllegalArgument(_) => "java.lang.IllegalArgumentException",
            AlignmentError::ArrayIndexOutOfBounds(_) => "java.lang.ArrayIndexOutOfBoundsException",
            AlignmentError::NegativeArraySize(_) => "java.lang.NegativeArraySizeException",
            AlignmentError::OutOfMemory => "java.lang.OutOfMemoryError",
        };
        Failure(3, format!("{class}: {e}"))
    })?;
    let startTrim = -left;
    let emptyAllele = ranges.iter().any(|r| r.is_empty());
    let front = if trimForward {
        startTrim - i32::from(emptyAllele && startTrim > 0)
    } else {
        0
    };
    let back = if trimReverse {
        endTrim - i32::from(emptyAllele && startTrim == 0)
    } else {
        0
    };
    if front == 0 && back == 0 {
        return Ok(inputVC);
    }

    let mut alleles = Vec::with_capacity(original.len());
    for a in original {
        if a.isSymbolic() || a == &Allele::SPAN_DEL {
            alleles.push(a.clone());
        } else {
            // Every concrete site allele is nonempty. The restored anchor
            // ensures that at least one base survives in each such allele.
            let bases = &a.getBases()[front as usize..(a.length() - back) as usize];
            alleles.push(
                Allele::create(bases, a.isReference())
                    .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?,
            );
        }
    }
    let genotypes = updateGenotypesWithMappedAlleles(inputVC.getGenotypes(), original, &alleles)?;
    // Both coordinate expressions use Java int arithmetic before widening.
    let start = inputVC.getStart().wrapping_add(front);
    let stop = start.wrapping_add(alleles[0].length()).wrapping_sub(1);
    let mut builder = VariantContextBuilder::fromVariant(&inputVC);
    builder
        .start(i64::from(start))
        .stop(i64::from(stop))
        .alleles(alleles)
        .genotypes(genotypes);
    builder.makeOwned().map_err(|e| {
        Failure(
            3,
            match e.getMessage() {
                Some(message) => format!("{}: {message}", e.className()),
                None => e.className().to_owned(),
            },
        )
    })
}

fn updateGenotypesWithMappedAlleles(
    originalGenotypes: &GenotypesContext,
    original: &[Allele],
    trimmed: &[Allele],
) -> HtsResult<GenotypesContext> {
    let alleleMapper: HashMap<_, _> = original.iter().zip(trimmed).collect();
    let mut updated = GenotypesContext::withCapacity(originalGenotypes.size()).map_err(error)?;
    for genotype in originalGenotypes.iterator().map_err(error)? {
        // AlleleMapper.remap retains no-calls and any other unmapped allele.
        let calls = genotype
            .getAlleles()
            .iter()
            .map(|a| alleleMapper.get(a).copied().unwrap_or(a).clone())
            .collect::<Vec<_>>();
        let g = GenotypeBuilder::fromGenotype(genotype)
            .alleles(calls)
            .make();
        updated.add(g).map_err(error)?;
    }
    Ok(updated)
}
