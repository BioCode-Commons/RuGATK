//! Population posterior updates on diploid variant records.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantAttribute as Value};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::borrow::Cow;

/// Borrow PLs when PP is the missing-value string. The upstream code
/// returns that array itself, so a block can share its PL and PP minima.
pub(crate) fn parsePosteriorsIntoPhredSpace<'a>(
    genotype: &'a Genotype,
    value: &Value,
) -> HtsResult<Option<Cow<'a, [i32]>>> {
    let fallback = || genotype.getPL().map(Cow::Borrowed);
    match value {
        Value::Null | Value::Missing => Ok(fallback()),
        Value::String(raw) if raw.starts_with('.') => Ok(fallback()),
        Value::String(raw) => {
            if raw.is_empty() {
                return Err(exception(
                    "java.lang.StringIndexOutOfBoundsException",
                    "String index out of range: 0",
                ));
            }
            let fields = raw.trim_end_matches(',');
            // Java String.split discards all trailing empty fields.
            let mut numbers = Vec::new();
            if !fields.is_empty() {
                for field in fields.split(',') {
                    numbers.push(parseInt(&JStr::from(field)).map_err(|_| {
                        exception(
                            "java.lang.NumberFormatException",
                            format!("For input string: \"{field}\""),
                        )
                    })?);
                }
            }
            Ok(Some(Cow::Owned(numbers)))
        }
        other => extractInts(other).map(|v| Some(Cow::Owned(v))),
    }
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) use population::*;

// The VCF writer also runs in the minimal build. Only population inference
// needs the optional math backend.
#[cfg(feature = "gkl-bgzf")]
mod population {
    use super::extractInts;
    use crate::{
        failure::HtsResult,
        gatk_variant_context_utils_native::{determineReferenceAlleleFromIter, makeGenotypeCall},
        genotype_assignment_method::GenotypeAssignmentMethod,
        math_utils_native::{dirichletMultinomial, Log10Math},
        qual_quantizer::log10,
        queryname_sam::exception,
        reference_confidence_variant_context_merger_native::remapAlleles,
        variant_walker::native::user,
        variant_walker_base_native::internal,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::{
        Allele, Genotype, GenotypeBuilder, GenotypeLikelihoods, GenotypesContext,
        VariantAttribute as Value, VariantContext as VC, VariantContextBuilder,
        VariantContextUtils,
    };
    use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
    use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr, math::exp_f64};
    use std::collections::HashMap;

    pub(crate) const MATH: Log10Math = Log10Math {
        exp: exp_f64,
        log10,
        pow10: probability_pow10,
        factorialLog: commons_math::combinatorics::factorial_log,
    };
    const MIN_SAMPLES_TO_USE_INPUTS: i32 = 10;
    pub(crate) struct PosteriorProbabilitiesOptions {
        pub snpPriorDirichlet: f64,
        pub indelPriorDirichlet: f64,
        pub useInputSamplesAlleleCounts: bool,
        pub useMLEAC: bool,
        pub ignoreInputSamplesForMissingResources: bool,
        pub useFlatPriorsForIndels: bool,
    }
    pub(crate) fn calculatePosteriorProbs(
        vc1: &VC,
        resources: &[&VC],
        numRefSamplesFromMissingResources: i32,
        opts: &PosteriorProbabilitiesOptions,
    ) -> HtsResult<VC> {
        let (newContext, pg) =
            calculatePosteriorGenotypes(vc1, resources, numRefSamplesFromMissingResources, opts)?;
        let mut builder = VariantContextBuilder::fromVariant(vc1);
        builder.genotypes(newContext);
        if let Some(value) = pg {
            builder.attribute("PG", value);
            VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, true)
                .map_err(internal)?;
        }
        builder.make().map_err(internal)
    }

    /// Consume the family-updated site when no caller needs its original INFO map.
    pub(crate) fn calculatePosteriorProbsOwned(
        vc1: VC,
        resources: &[&VC],
        numRefSamplesFromMissingResources: i32,
        opts: &PosteriorProbabilitiesOptions,
    ) -> HtsResult<VC> {
        let (genotypes, pg) =
            calculatePosteriorGenotypes(&vc1, resources, numRefSamplesFromMissingResources, opts)?;
        let mut builder = VariantContextBuilder::fromOwnedVariant(vc1);
        builder.genotypes(genotypes);
        if let Some(value) = pg {
            builder.attribute("PG", value);
            builder
                .makeOwnedWithChromosomeCounts(true)
                .map_err(internal)
        } else {
            builder.makeOwned().map_err(internal)
        }
    }

    fn calculatePosteriorGenotypes(
        vc1: &VC,
        resources: &[&VC],
        numRefSamplesFromMissingResources: i32,
        opts: &PosteriorProbabilitiesOptions,
    ) -> HtsResult<(GenotypesContext, Option<Value>)> {
        let useDiscoveredACForMissing = !opts.ignoreInputSamplesForMissingResources
            && (vc1.getNSamples() >= MIN_SAMPLES_TO_USE_INPUTS
                || numRefSamplesFromMissingResources != 0);
        let mut totalAlleleCounts = HashMap::<Allele, i32>::new();
        let allAlleles = resources.iter().copied().chain(std::iter::once(vc1));
        let commonRef = determineReferenceAlleleFromIter(allAlleles, Some(vc1.getStart()))?
            .ok_or("Missing reference allele")?;
        let origAllelesRemapped = remapAlleles(vc1, commonRef)?;
        for &r in resources {
            if r.getStart() == vc1.getStart() {
                let remapped = remapAlleles(r, commonRef)?;
                addAlleleCounts(&mut totalAlleleCounts, r, &remapped, !opts.useMLEAC)?;
            }
        }
        if (opts.useInputSamplesAlleleCounts && !resources.is_empty())
            || (resources.is_empty() && useDiscoveredACForMissing)
        {
            addAlleleCounts(
                &mut totalAlleleCounts,
                vc1,
                &origAllelesRemapped,
                !opts.useMLEAC,
            )?;
        }
        let referenceAlleleCountForMissing = if resources.is_empty() {
            numRefSamplesFromMissingResources.wrapping_mul(2)
        } else {
            0
        };
        let entry = totalAlleleCounts.entry(commonRef.clone()).or_default();
        *entry = entry.wrapping_add(referenceAlleleCountForMissing);
        let nonRefPrior = opts.snpPriorDirichlet.max(opts.indelPriorDirichlet);
        let mut alleleCounts = Vec::with_capacity(origAllelesRemapped.len());
        for a in origAllelesRemapped.iter() {
            let prior = if a.length() == commonRef.length() {
                opts.snpPriorDirichlet
            } else if a.isSymbolic() {
                nonRefPrior
            } else {
                opts.indelPriorDirichlet
            };
            alleleCounts.push(prior + f64::from(*totalAlleleCounts.get(a).unwrap_or(&0)));
        }
        let nonRefInd = vc1.getAlleleIndex(&Allele::NON_REF_ALLELE);
        if nonRefInd >= 0 {
            let resourceOnlyCounts = totalAlleleCounts
                .iter()
                .filter(|(a, _)| !origAllelesRemapped.contains(a))
                .map(|(_, n)| f64::from(*n))
                .sum::<f64>();
            alleleCounts[nonRefInd as usize] = nonRefPrior + resourceOnlyCounts;
        }
        let useFlatPriors = (!vc1.isSNP() && opts.useFlatPriorsForIndels)
            || (resources.is_empty()
                && !useDiscoveredACForMissing
                && numRefSamplesFromMissingResources == 0);
        let ploidy = vc1.getMaxPloidy(2).map_err(internal)?;
        if ploidy != 2 {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Genotype posteriors not yet implemented for ploidy != 2",
            ));
        }
        // The prior used for PG is the same, in the same allele order, for every sample.
        let priors = getDirichletPrior(&alleleCounts, ploidy, useFlatPriors)?;
        let mut newContext = GenotypesContext::withCapacity(vc1.getNSamples()).map_err(internal)?;
        for original in vc1.getGenotypes().iterator().map_err(internal)? {
            let mut builder = GenotypeBuilder::fromGenotype(original);
            builder.phased(original.isPhased());
            if let Some(likelihoods) = parsePosteriorsIntoProbSpace(original)? {
                let posteriors = calculatePosteriorProbsForSample(likelihoods, &priors)?;
                let mut best = 0;
                for i in 1..posteriors.len() {
                    if posteriors[i] > posteriors[best] {
                        best = i;
                    }
                }
                let gq =
                    GenotypeLikelihoods::getGQLog10FromLikelihoods(best as i32, Some(&posteriors))
                        .map_err(internal)?;
                makeGenotypeCall(
                    &mut builder,
                    GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
                    Some(&posteriors),
                    best,
                    gq,
                    vc1.getAlleles(),
                    original,
                )?;
                builder
                    .attribute("PP", asPLs(posteriors)?)
                    .map_err(internal)?;
                if !builder.make().hasPL() {
                    let alleles = crate::genotypes_cache::get(original.getPloidy(), best as i32)
                        .map_err(internal)?
                        .as_allele_list(vc1.getAlleles())
                        .map_err(internal)?
                        .into_iter()
                        .cloned()
                        .collect::<Vec<_>>();
                    builder.log10PError(gq).alleles(alleles);
                }
            }
            newContext.add(builder.make()).map_err(internal)?;
        }
        let pg = if vc1.getAlternateAlleles().len() == 1 && nonRefInd >= 0 {
            None
        } else {
            Some(asPLs(priors)?)
        };
        Ok((newContext, pg))
    }

    pub(crate) fn asPLs(likelihoods: Vec<f64>) -> HtsResult<Value> {
        let pls = GenotypeLikelihoods::fromLog10Likelihoods(likelihoods)
            .getAsPLs()
            .map_err(internal)?
            .ok_or("Missing genotype likelihoods")?;
        Ok(Value::List(pls.into_iter().map(Value::Integer).collect()))
    }
    fn hasRealLikelihoods(genotype: &Genotype) -> bool {
        genotype.hasLikelihoods()
            && (!genotype.hasDP()
                || genotype.getDP() != 0
                || genotype.getPL().is_some_and(|pl| pl.iter().any(|&n| n > 0)))
    }
    fn getLikelihoodsVector(genotype: &Genotype) -> HtsResult<Option<Vec<f64>>> {
        if !hasRealLikelihoods(genotype) {
            return Ok(None);
        }
        let likelihoods = genotype
            .getLikelihoods()
            .ok_or("Expected genotype likelihoods")?;
        Ok(likelihoods
            .getAsVector()
            .map_err(internal)?
            .map(<[f64]>::to_vec))
    }
    fn parsePosteriorsIntoProbSpace(genotype: &Genotype) -> HtsResult<Option<Vec<f64>>> {
        match genotype.getExtendedAttribute("PP") {
            None | Some(Value::Null | Value::Missing) => getLikelihoodsVector(genotype),
            Some(Value::String(s)) if s.starts_with('.') => getLikelihoodsVector(genotype),
            Some(Value::String(s)) => s
                .trim_end_matches(',')
                .split(',')
                .map(|raw| {
                    parseDouble(&JStr::from(raw))
                        .map(|n| n / -10.0)
                        .map_err(|_| {
                            exception(
                                "java.lang.NumberFormatException",
                                format!("For input string: \"{raw}\""),
                            )
                        })
                })
                .collect::<HtsResult<Vec<_>>>()
                .map(Some),
            Some(v) => Ok(Some(
                extractInts(&v)?
                    .into_iter()
                    .map(|n| f64::from(n) / -10.)
                    .collect(),
            )),
        }
    }
    fn calculatePosteriorProbsForSample(
        mut likelihoods: Vec<f64>,
        priors: &[f64],
    ) -> HtsResult<Vec<f64>> {
        if likelihoods.len() != priors.len() {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!(
                    "Likelihoods not of correct size: expected {}, observed {}",
                    priors.len(),
                    likelihoods.len()
                ),
            ));
        }
        for (value, prior) in likelihoods.iter_mut().zip(priors) {
            *value += prior;
        }
        MATH.normalizeLog10(&mut likelihoods)?;
        Ok(likelihoods)
    }
    fn getDirichletPrior(
        knownCountsByAllele: &[f64],
        ploidy: i32,
        useFlatPrior: bool,
    ) -> HtsResult<Vec<f64>> {
        if ploidy != 2 {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Genotype priors not yet implemented for ploidy != 2",
            ));
        }
        let n = knownCountsByAllele.len();
        let count = n.checked_mul(n + 1).ok_or("Too many alleles")? / 2;
        if useFlatPrior {
            return Ok(vec![1.; count]);
        }
        let mut priors = Vec::with_capacity(count);
        let mut counts = vec![0; n];
        for allele2 in 0..n {
            counts[allele2] += 1;
            for allele1 in 0..=allele2 {
                counts[allele1] += 1;
                priors.push(dirichletMultinomial(knownCountsByAllele, &counts)?);
                counts[allele1] -= 1;
            }
            counts[allele2] -= 1;
        }
        Ok(priors)
    }
    fn addAlleleCounts(
        counts: &mut HashMap<Allele, i32>,
        context: &VC,
        remappedAlleles: &[Allele],
        useAC: bool,
    ) -> HtsResult<()> {
        let ac = if context.hasAttribute("MLEAC") && !useAC {
            getAlleleCounts("MLEAC", context)?
        } else if context.hasAttribute("AC") {
            getAlleleCounts("AC", context)?
        } else {
            context
                .getAlternateAlleles()
                .iter()
                .map(|a| context.getCalledChrCountForAllele(a).map_err(internal))
                .collect::<HtsResult<Vec<_>>>()?
        };
        let an = if context.hasAttribute("AN") {
            context.getAttributeAsInt("AN", -1).map_err(internal)?
        } else {
            context.getCalledChrCount().map_err(internal)?
        };
        let refCount = an
            .wrapping_sub(ac.iter().fold(0i32, |sum, x| sum.wrapping_add(*x)))
            .max(0);
        for (i, allele) in remappedAlleles.iter().enumerate() {
            let count = if allele.isReference() {
                refCount
            } else {
                ac[i - 1]
            };
            let entry = counts.entry(allele.clone()).or_default();
            *entry = entry.wrapping_add(count);
        }
        Ok(())
    }
    fn getAlleleCounts(key: &str, context: &VC) -> HtsResult<Vec<i32>> {
        let raw = context.getAttribute(key).ok_or("Missing allele counts")?;
        // Java validates the number of values before parsing their contents,
        // including when a multiallelic record carries a single missing value.
        let n = match raw {
            Value::List(v) => v.len(),
            Value::Integers(v) => v.len(),
            _ => 1,
        };
        if n != context.getAlternateAlleles().len() {
            return Err(user(format!("Variant does not contain the same number of MLE allele counts as alternate alleles for record at {}:{}",context.getContig(),context.getStart())));
        }
        extractInts(raw)
    }
}

fn extractInts(value: &Value) -> HtsResult<Vec<i32>> {
    fn number(v: &Value) -> HtsResult<i32> {
        match v {
            Value::Integer(n) => Ok(*n),
            Value::String(s) => {
                rupicard_jdk::java::lang::integer::parseInt(&JStr::from(s.as_str())).map_err(|_| {
                    exception(
                        "java.lang.NumberFormatException",
                        format!("For input string: \"{s}\""),
                    )
                })
            }
            _ => Err(Failure(3, "Unsupported allele count type".to_string())),
        }
    }
    match value {
        Value::Integers(v) => Ok(v.clone()),
        Value::List(v) => v.iter().map(number).collect(),
        other => Ok(vec![number(other)?]),
    }
}
