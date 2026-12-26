//! Diploid biallelic trio calculations from FamilyLikelihoods.java.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_variant_context_utils_native::makeGenotypeCall,
    genotype_assignment_method::GenotypeAssignmentMethod,
    posterior_probabilities_utils_native::{asPLs, MATH},
    qual_quantizer::log10,
    queryname_sam::exception,
    sample_db::{SampleDB, Trio},
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Genotype, GenotypeBuilder, GenotypeLikelihoods, GenotypeType, GenotypesContext,
    VariantAttribute as Value, VariantContext as VC,
};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
use std::collections::BTreeSet;

const LOG10_OF_ONE_THIRD: f64 = -0.4771213;
type Log10GL = [f64; 3];
type Matrix = [f64; 27];

pub(crate) struct FamilyLikelihoods {
    trios: Vec<Trio>,
    log10Coefficients: Matrix,
}

impl FamilyLikelihoods {
    pub(crate) fn new(db: &SampleDB, deNovoPrior: f64, samples: &[String]) -> HtsResult<Self> {
        let trios = setTrios(db, samples)?;
        let log10Coefficients = buildMatrices(deNovoPrior);
        Ok(Self { trios, log10Coefficients })
    }

    pub(crate) fn calculatePosteriorGLs(&self, vc: &VC) -> HtsResult<GenotypesContext> {
        let mut updated = GenotypesContext::copy(vc.getGenotypes()).map_err(internal)?;
        for trio in &self.trios {
            let (Some(m), Some(f), Some(c)) = (
                vc.getGenotype(trio.getMaternalID()).map_err(internal)?,
                vc.getGenotype(trio.getPaternalID()).map_err(internal)?,
                vc.getGenotype(trio.getChildID()).map_err(internal)?,
            ) else {
                continue;
            };
            self.updateFamilyGenotypes(vc, [m, f, c], &mut updated)?;
        }
        Ok(updated)
    }

    fn updateFamilyGenotypes(
        &self,
        vc: &VC,
        members: [&Genotype; 3],
        updated: &mut GenotypesContext,
    ) -> HtsResult<()> {
        let [mother, father, child] = members;
        let mgl = getLikelihoodsAsMapSafeNull(mother)?;
        let fgl = getLikelihoodsAsMapSafeNull(father)?;
        let cgl = getLikelihoodsAsMapSafeNull(child)?;
        if !hasCalledGT(child) || !(hasCalledGT(mother) || hasCalledGT(father)) {
            return Ok(());
        }
        let mut matrix = [0.; 27];
        for (m, lm) in mgl.iter().enumerate() {
            for (f, lf) in fgl.iter().enumerate() {
                for (c, lc) in cgl.iter().enumerate() {
                    let idx = getLikelihoodMatrixIndex(m, f, c);
                    matrix[idx] = self.log10Coefficients[idx] + (lm + lf + lc);
                }
            }
        }
        getUpdatedGenotypes(vc, members, &matrix, updated)
    }
}

fn setTrios(db: &SampleDB, samples: &[String]) -> HtsResult<Vec<Trio>> {
    let ids: BTreeSet<_> = samples.iter().map(String::as_str).collect();
    let mut trios = Vec::new();
    for family in db.getFamilies(Some(&ids)).into_values() {
        if family.len() != 3 {
            continue;
        }
        for child in &family {
            if let Some((mother, father)) = db.getParents(child) {
                if family.iter().any(|s| s.id == mother.id) && family.iter().any(|s| s.id == father.id) {
                    trios.push(Trio::new(mother, father, child)?);
                }
            }
        }
    }
    Ok(trios)
}

fn buildMatrices(prior: f64) -> Matrix {
    // These constants depend only on the command line, never on the locus.
    let coeff = [log10(1. - 10. * prior - prior * prior), log10(prior), log10(prior * prior)];
    let mut matrix = [0.; 27];
    for m in 0..3 {
        for f in 0..3 {
            for c in 0..3 {
                matrix[getLikelihoodMatrixIndex(m, f, c)] = coeff[getCombinationMVCount(m, f, c)];
            }
        }
    }
    matrix
}

// The three called genotype types are HOM_REF, HET and HOM_VAR, in that order.
fn getCombinationMVCount(m: usize, f: usize, c: usize) -> usize {
    match c {
        0 => usize::from(m == 2) + usize::from(f == 2),
        2 => usize::from(m == 0) + usize::from(f == 0),
        _ => usize::from(m == f && m != 1),
    }
}
fn getLikelihoodMatrixIndex(m: usize, f: usize, c: usize) -> usize {
    m * 9 + f * 3 + c
}
fn hasCalledGT(g: &Genotype) -> bool {
    matches!(g.getType(), GenotypeType::HOM_REF | GenotypeType::HET | GenotypeType::HOM_VAR)
}
fn maxElementIndex(values: &Log10GL) -> usize {
    let mut index = 0;
    for i in 1..3 {
        if values[i] > values[index] {
            index = i;
        }
    }
    index
}
fn scaleLogSpaceArrayForNumericalStability(mut values: Log10GL) -> Log10GL {
    let max = values[maxElementIndex(&values)];
    for value in &mut values {
        *value -= max;
    }
    values
}
fn normalizeFromLog10(values: Log10GL) -> Log10GL {
    let weights = scaleLogSpaceArrayForNumericalStability(values).map(MATH.pow10);
    let sum = weights[0] + weights[1] + weights[2];
    weights.map(|w| w / sum)
}

fn invalidCount(g: &Genotype, n: usize, key: &str) -> crate::failure::Failure {
    user(format!(
        "{} has {n} {key} values, should be 3 since only the diploid case is supported when applying family priors.",
        g.toString()
    ))
}
fn originalLikelihoods(g: &Genotype) -> HtsResult<Log10GL> {
    let pl = g.getPL().ok_or("Missing PL values")?;
    let values: &[i32; 3] = pl.try_into().map_err(|_| invalidCount(g, pl.len(), "PL"))?;
    Ok(values.map(|p| f64::from(p) / -10.))
}
fn getLikelihoodsAsMapSafeNull(g: &Genotype) -> HtsResult<Log10GL> {
    if !hasCalledGT(g) {
        return Ok([LOG10_OF_ONE_THIRD; 3]);
    }
    let values = if let Some(pp) = g.getExtendedAttribute("PP") {
        let Value::String(s) = pp else {
            return Err(exception("java.lang.ClassCastException", "Expected a string for FORMAT/PP"));
        };
        let values = s.trim_end_matches(',').split(',').map(|raw| {
            parseDouble(&JStr::from(raw)).map(|v| v / -10.).map_err(|_| {
                exception("java.lang.NumberFormatException", format!("For input string: \"{raw}\""))
            })
        }).collect::<HtsResult<Vec<_>>>()?;
        values.try_into().map_err(|v: Vec<_>| invalidCount(g, v.len(), "PP"))?
    } else if g.hasLikelihoods() {
        originalLikelihoods(g)?
    } else {
        return Ok([LOG10_OF_ONE_THIRD; 3]);
    };
    Ok(scaleLogSpaceArrayForNumericalStability(values))
}

fn getPosteriors(matrix: &Matrix, member: usize) -> HtsResult<Log10GL> {
    let mut posteriors = [0.; 3];
    for (i, value) in posteriors.iter_mut().enumerate() {
        let mut marginal = [0.; 9];
        for a in 0..3 {
            for b in 0..3 {
                let index = match member {
                    0 => getLikelihoodMatrixIndex(i, a, b),
                    1 => getLikelihoodMatrixIndex(a, i, b),
                    _ => getLikelihoodMatrixIndex(a, b, i),
                };
                marginal[a * 3 + b] = matrix[index];
            }
        }
        // This overload reports invalid log10 probabilities only once a trio
        // is evaluated. Do not reject a prior when reading the command line.
        *value = MATH.log10SumLog10(&marginal).map_err(|_| {
            exception(
                "java.lang.IllegalArgumentException",
                "log10p values must be non-infinite and non-NAN",
            )
        })?;
    }
    Ok(scaleLogSpaceArrayForNumericalStability(posteriors))
}

fn phredScaleJoint(probability: f64) -> i32 {
    let scale = (-10. * log10(1. - probability)).abs();
    if scale < 127. { scale as i32 } else { 127 }
}
fn getUpdatedGenotypes(
    vc: &VC,
    members: [&Genotype; 3],
    matrix: &Matrix,
    updated: &mut GenotypesContext,
) -> HtsResult<()> {
    let posterior = [getPosteriors(matrix, 0)?, getPosteriors(matrix, 1)?, getPosteriors(matrix, 2)?];
    let (jl, jp) = if members.iter().all(|g| hasCalledGT(g) && g.hasLikelihoods()) {
        let mut likelihood = 1.;
        let mut probability = 1.;
        for (g, logs) in members.iter().zip(posterior) {
            let probs = normalizeFromLog10(logs);
            let index = maxElementIndex(&probs);
            likelihood *= normalizeFromLog10(originalLikelihoods(g)?)[index];
            probability *= probs[index];
        }
        (phredScaleJoint(likelihood), phredScaleJoint(probability))
    } else {
        (-1, -1)
    };
    for (g, post) in members.into_iter().zip(posterior) {
        if hasCalledGT(g) {
            updated.replace(getUpdatedGenotype(vc, g, jl, jp, post)?).map_err(internal)?;
        }
    }
    Ok(())
}
fn getUpdatedGenotype(
    vc: &VC,
    g: &Genotype,
    jl: i32,
    jp: i32,
    post: Log10GL,
) -> HtsResult<Genotype> {
    let mut builder = GenotypeBuilder::fromGenotype(g);
    let best = maxElementIndex(&post);
    let gq = GenotypeLikelihoods::getGQLog10FromLikelihoods(best as i32, Some(&post))
        .map_err(internal)?;
    let retainedAttributes = makeGenotypeCall(
        &mut builder,
        GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
        Some(&post),
        best,
        gq,
        vc.getAlleles(),
        g,
    )?;
    // makeGenotypeCall clears attributes for the zero-coverage early return.
    // Else the builder already has its own snapshot of the original fields.
    if !retainedAttributes {
        builder.attributes(&g.getExtendedAttributes()).map_err(internal)?;
    }
    // FamilyLikelihoods restores the original PP on top of the computed one.
    if !g.hasExtendedAttribute("PP") {
        builder.attribute("PP", asPLs(post.to_vec())?).map_err(internal)?;
    }
    builder.attribute("JL", Value::Integer(jl)).map_err(internal)?;
    builder.attribute("JP", Value::Integer(jp)).map_err(internal)?;
    Ok(builder.make())
}
