//! Likelihood-based alternate allele selection from GATK 4.7.0.0 AlleleSubsettingUtils.
use crate::genotypes_cache;

/// One HTSJDK genotype's sample name, ploidy, and decoded log10 likelihood vector.
/// Missing likelihoods correspond to a null `Genotype.getLikelihoods()` result.
pub struct SampleLikelihoods<'a> {
    pub name: &'a str,
    pub ploidy: i32,
    pub log10_likelihoods: Option<&'a [f64]>,
}

/// Accumulate the best genotype's log-likelihood advantage over homozygous
/// reference once for each distinct alternate allele present in that genotype.
pub fn calculate_likelihood_sums(
    allele_count: usize,
    samples: &[SampleLikelihoods<'_>],
    default_ploidy: i32,
    count_alleles_without_hom_ref: bool,
) -> Result<Vec<f64>, &'static str> {
    let mut sums = vec![0.0; allele_count];
    // HTSJDK iterateInSampleNameOrder() uses Java String's UTF-16 ordering.
    let mut samples: Vec<_> = samples.iter().collect();
    samples.sort_by(|a, b| a.name.encode_utf16().cmp(b.name.encode_utf16()));
    for sample in samples {
        let Some(gls) = sample.log10_likelihoods else {
            continue;
        };
        add_likelihood(
            &mut sums,
            gls,
            sample.ploidy,
            default_ploidy,
            count_alleles_without_hom_ref,
        )?;
    }
    Ok(sums)
}

fn add_likelihood(
    sums: &mut [f64],
    gls: &[f64],
    sample_ploidy: i32,
    default_ploidy: i32,
    count_alleles_without_hom_ref: bool,
) -> Result<(), &'static str> {
    let mut best = usize::from(count_alleles_without_hom_ref);
    if best >= gls.len() {
        return Err("no likelihood in the requested genotype range");
    }
    for i in best + 1..gls.len() {
        if gls[i] > gls[best] {
            best = i;
        }
    }
    let difference = (gls[best] - gls[0]).abs();
    add_best_likelihood(sums, sample_ploidy, default_ploidy, best, difference)
}

fn add_best_likelihood(
    sums: &mut [f64],
    sample_ploidy: i32,
    default_ploidy: i32,
    best: usize,
    difference: f64,
) -> Result<(), &'static str> {
    let ploidy = if sample_ploidy > 0 {
        sample_ploidy
    } else {
        default_ploidy
    };
    let best = i32::try_from(best).map_err(|_| "genotype index exceeds Java int range")?;
    let genotype = genotypes_cache::get(ploidy, best)?;
    for &(allele, _) in genotype.allele_counts() {
        if allele != 0 {
            if let Some(sum) = sums.get_mut(allele as usize) {
                *sum += difference;
            }
        }
    }
    Ok(())
}

/// Select the highest scoring proper alternates, retaining reference and `<NON_REF>`
/// in their original positions. Equal scores are resolved by input order.
pub fn filter_to_max_number_of_alt_alleles_based_on_scores<'a, A: AsRef<str>>(
    num_alt_alleles_to_keep: usize,
    alleles: &'a [A],
    likelihood_sums: &[f64],
) -> Result<Vec<&'a A>, &'static str> {
    let non_ref = alleles.iter().position(|a| a.as_ref() == "<NON_REF>");
    let alternatives = rank_alternates(
        alleles.len(),
        non_ref,
        num_alt_alleles_to_keep,
        likelihood_sums,
    )?;
    Ok(alleles
        .iter()
        .enumerate()
        .filter_map(|(i, a)| {
            (i == 0 || Some(i) == non_ref || alternatives.binary_search(&i).is_ok()).then_some(a)
        })
        .collect())
}

/// Select alleles for the genotyping engine. The first input allele is reference.
pub fn calculate_most_likely_alleles<'a, A: AsRef<str>>(
    alleles: &'a [A],
    samples: &[SampleLikelihoods<'_>],
    default_ploidy: i32,
    num_alt_alleles_to_keep: usize,
    ensure_return_contains_alt: bool,
) -> Result<Vec<&'a A>, &'static str> {
    if alleles.is_empty() || default_ploidy <= 0 || num_alt_alleles_to_keep == 0 {
        return Err("reference allele, positive default ploidy and positive allele limit required");
    }
    let proper_alts = alleles[1..]
        .iter()
        .filter(|a| a.as_ref() != "<NON_REF>")
        .count();
    if num_alt_alleles_to_keep >= proper_alts {
        return Ok(alleles.iter().collect());
    }
    let sums = calculate_likelihood_sums(
        alleles.len(),
        samples,
        default_ploidy,
        ensure_return_contains_alt,
    )?;
    filter_to_max_number_of_alt_alleles_based_on_scores(num_alt_alleles_to_keep, alleles, &sums)
}

/// Primitive equivalent of remapRLengthList with zero as the filler.
/// A missing high index gets zero; a negative list index is an error.
#[allow(non_snake_case)]
pub fn generateAD(
    originalAD: &[i32],
    indexesOfRelevantAlleles: &[i32],
) -> Result<Vec<i32>, String> {
    indexesOfRelevantAlleles.iter().map(|&index|{
        if index<0{
            return Err(format!("java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {}",originalAD.len()));
        }
        Ok(originalAD.get(index as usize).copied().unwrap_or_default())
    }).collect()
}

#[path = "AlleleSubsettingUtils/native.rs"]
mod subset_native;

#[allow(non_snake_case)]
pub mod native {
    pub use super::subset_native::subsetAlleles;
    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn subsettedPLIndices(
        ploidy: i32,
        originalCount: i32,
        keep: &[i32],
    ) -> HtsResult<Vec<i32>> {
        Ok(super::subset_native::subsettedPLIndices(ploidy, originalCount, keep)?.indices)
    }
    pub use super::subset_native::subsetAllelesWithPriors;
    pub(crate) use super::subset_native::{addInfoFieldAnnotations,subsetSomaticAlleles};

    pub fn remapRLengthList<T: Clone>(original: Vec<T>, indices: &[i32], filler: T) -> HtsResult<Vec<T>> {
        remapList(original, indices, 0, filler)
    }

    pub fn remapALengthList<T: Clone>(original: Vec<T>, indices: &[i32], filler: T) -> HtsResult<Vec<T>> {
        remapList(original, indices, 1, filler)
    }

    fn remapList<T: Clone>(original: Vec<T>, indices: &[i32], offset: usize, filler: T) -> HtsResult<Vec<T>> {
        if original.len() + offset == indices.len()
            && indices.iter().enumerate().skip(offset).all(|(i, &j)| i as i32 == j)
        {
            return Ok(original);
        }
        let mut values = Vec::with_capacity(indices.len().saturating_sub(offset));
        for &i in indices.iter().skip(offset) {
            let old = i.wrapping_sub(offset as i32);
            if old < 0 {
                return Err(Failure(3, format!(
                    "java.lang.IndexOutOfBoundsException: Index {old} out of bounds for length {}", original.len()
                )));
            }
            values.push(original.get(old as usize).unwrap_or(&filler).clone());
        }
        Ok(values)
    }
    use crate::{
        failure::{Failure, HtsResult},
        genotype_index_calculator::native::indexOfFirstGenotypeWithAllele,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, Genotype, VariantContext};

    /// Keep the original allele order. The no-subsetting branch must not
    /// force decoding of a lazy GenotypesContext.
    pub fn calculateMostLikelyAlleles(
        vc: &VariantContext,
        defaultPloidy: i32,
        numAltAllelesToKeep: i32,
        ensureReturnContainsAlt: bool,
    ) -> HtsResult<std::borrow::Cow<'_, [Allele]>> {
        if defaultPloidy <= 0 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: default ploidy must be > 0 but defaultPloidy={defaultPloidy}"
            )));
        }
        if numAltAllelesToKeep <= 0 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: numAltAllelesToKeep must be > 0, but numAltAllelesToKeep={numAltAllelesToKeep}"
            )));
        }
        let excluded = if vc.hasAllele(&Allele::NON_REF_ALLELE) { 2 } else { 1 };
        if numAltAllelesToKeep >= vc.getNAlleles() - excluded {
            return Ok(std::borrow::Cow::Borrowed(vc.getAlleles()));
        }
        let sums = calculateLikelihoodSums(vc, defaultPloidy, ensureReturnContainsAlt)?;
        filterToMaxNumberOfAltAllelesBasedOnScores(numAltAllelesToKeep, vc.getAlleles(), &sums)
            .map(std::borrow::Cow::Owned)
    }

    pub(crate) fn filterToMaxNumberOfAltAllelesBasedOnScores(
        numAltAllelesToKeep: i32,
        alleles: &[Allele],
        likelihoodSums: &[f64],
    ) -> HtsResult<Vec<Allele>> {
        let non_ref = alleles.iter().position(|a| a == &Allele::NON_REF_ALLELE);
        let keep = super::rank_alternates(
            alleles.len(), non_ref, numAltAllelesToKeep as usize, likelihoodSums,
        ).map_err(|message| Failure(3, message.to_owned()))?;
        Ok(alleles.iter().enumerate().filter_map(|(i, a)| {
            (i == 0 || Some(i) == non_ref || keep.binary_search(&i).is_ok()).then(|| a.clone())
        }).collect())
    }

    /// HTSJDK resolves each name through the context's own lookup table.
    /// Accumulation order affects rounding and the ranking of tied scores.
    pub fn calculateLikelihoodSums(
        vc: &VariantContext,
        defaultPloidy: i32,
        countAllelesWithoutHomRef: bool,
    ) -> HtsResult<Vec<f64>> {
        let mut sums = vec![0.0; vc.getAlleles().len()];
        let ordered = vc.getGenotypes().iterateInSampleNameOrder().map_err(|e| {
            Failure(3, match e.getMessage() {
                Some(message) => format!("{}: {message}", e.className()),
                None => e.className().to_owned(),
            })
        })?;
        for genotype in ordered {
            let Some(values) = genotype.getPL() else { continue };
            // MathUtils.maxElementIndex rejects an empty array. For a
            // singleton and start=1 it returns 1, then the GL access fails.
            if values.is_empty() {
                return Err(Failure(3, "java.lang.IllegalArgumentException: array may not be empty".into()));
            }
            if countAllelesWithoutHomRef && values.len() == 1 {
                return Err(Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1".into(),
                ));
            }
            // GL = PL / -10.0 is strictly decreasing over the i32 domain.
            // Compare PLs directly, keeping the first tie. Convert only the
            // two terms, in Java's order, to avoid changing rounding.
            let mut best = usize::from(countAllelesWithoutHomRef);
            for i in best + 1..values.len() {
                if values[i] < values[best] {
                    best = i;
                }
            }
            // The all-reference genotype contributes to no alternate.
            if best == 0 && (genotype.getPloidy() > 0 || defaultPloidy > 0) {
                continue;
            }
            let difference = (f64::from(values[best]) / -10.0 - f64::from(values[0]) / -10.0).abs();
            super::add_best_likelihood(
                &mut sums, genotype.getPloidy(), defaultPloidy, best, difference,
            ).map_err(|message| Failure(3, message.to_owned()))?;
        }
        Ok(sums)
    }

    fn indexOfBestDel(alleles: &[Allele], pls: &[i32], ploidy: i32) -> HtsResult<Option<i32>> {
        let mut best = None;
        let mut minimum = i32::MAX;
        for (i, allele) in alleles.iter().enumerate() {
            if allele != &Allele::SPAN_DEL {
                continue;
            }
            let next = indexOfFirstGenotypeWithAllele(ploidy, i as i32 + 1)
                .map_err(|message| Failure(3, message))?;
            let index = (next as i32).wrapping_sub(1);
            let pl = *pls.get(index as usize).ok_or_else(|| Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}", pls.len()
            )))?;
            if pl < minimum {
                minimum = pl;
                best = Some(i as i32);
            }
        }
        Ok(best)
    }

    /// Return the mapping and whether a subsequent sample could choose a
    /// different deletion. This also covers an AD-only first sample.
    pub fn getIndexesOfRelevantAllelesForGVCF(
        remapped: &[Allele],
        targets: &[Allele],
        position: i32,
        genotype: &Genotype,
        somatic: bool,
    ) -> HtsResult<(Vec<i32>, bool)> {
        if remapped.is_empty() || targets.is_empty() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: The collection is empty: collection must not be null or empty.".into()));
        }
        let fallback = remapped.iter().position(|a| a == &Allele::NON_REF_ALLELE)
            .ok_or_else(|| Failure(2, format!("The list of input alleles must contain <NON_REF> as an allele but that is not the case at position {position}; please use the Haplotype Caller with gVCF output to generate appropriate records")))? as i32;
        let mut indices = Vec::with_capacity(targets.len());
        indices.push(0);
        let mut sample_specific = false;
        for target in &targets[1..] {
            if !somatic && target == &Allele::SPAN_DEL
                && remapped.iter().filter(|a| **a == Allele::SPAN_DEL).nth(1).is_some()
            {
                sample_specific = true;
                if let Some(pls) = genotype.getPL() {
                    indices.push(indexOfBestDel(remapped, pls, genotype.getPloidy())?.unwrap_or(fallback));
                    continue;
                }
            }
            indices.push(remapped.iter().position(|a| a == target).map_or(fallback, |i| i as i32));
        }
        Ok((indices, sample_specific))
    }
}

fn rank_alternates(
    allele_count: usize,
    non_ref: Option<usize>,
    num_alt_alleles_to_keep: usize,
    likelihood_sums: &[f64],
) -> Result<Vec<usize>, &'static str> {
    let mut alternatives: Vec<_> = (1..allele_count).filter(|&i| Some(i) != non_ref).collect();
    if alternatives.len() > 1
        && alternatives
            .last()
            .is_some_and(|&i| i >= likelihood_sums.len())
    {
        return Err("missing likelihood sum for an alternate allele");
    }
    // Java Double.compare canonicalizes all NaNs and distinguishes signed zero.
    let score = |i: usize| {
        let x = likelihood_sums[i];
        if x.is_nan() {
            f64::NAN
        } else {
            x
        }
    };
    alternatives.sort_by(|&a, &b| score(b).total_cmp(&score(a)));
    alternatives.truncate(num_alt_alleles_to_keep);
    alternatives.sort_unstable();
    Ok(alternatives)
}

/// Allele fractions omit the reference. A missing alternate is represented
/// by positive zero, as in remapALengthList(..., 0.0).
#[allow(non_snake_case)]
pub fn generateAF(
    originalAF: &[f64],
    indexesOfRelevantAlleles: &[i32],
) -> Result<Vec<f64>, String> {
    indexesOfRelevantAlleles
        .iter()
        .skip(1)
        .map(|&index| {
            let old = index.wrapping_sub(1);
            if old < 0 {
                return Err(format!(
                    "java.lang.IndexOutOfBoundsException: Index {old} out of bounds for length {}",
                    originalAF.len()
                ));
            }
            Ok(originalAF.get(old as usize).copied().unwrap_or(0.0))
        })
        .collect()
}
