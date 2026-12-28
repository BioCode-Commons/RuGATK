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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn addInfoFieldAnnotations(
    env: &mut jni::JNIEnv,
    vc: &jni::objects::JObject,
    builder: &jni::objects::JObject,
    keepOriginalChrCounts: bool,
) -> jni::errors::Result<()> {
    use jni::errors::Error;
    let alleles = env
        .call_method(builder, "getAlleles", "()Ljava/util/List;", &[])?
        .l()?;
    let size = env.call_method(&alleles, "size", "()I", &[])?.i()?;
    if size < 2 {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "the variant context builder must contain at least 2 alleles",
        )?;
        return Err(Error::JavaException);
    }
    let original = env
        .call_method(vc, "getAlleles", "()Ljava/util/List;", &[])?
        .l()?;
    let keepOriginal = env.call_method(original, "size", "()I", &[])?.i()? == size;
    let mut indices = Vec::with_capacity(size as usize);
    for i in 0..size {
        let a = env
            .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;
        indices.push(
            env.call_method(
                vc,
                "getAlleleIndex",
                "(Lhtsjdk/variant/variantcontext/Allele;)I",
                &[(&a).into()],
            )?
            .i()?,
        );
        env.delete_local_ref(a)?;
    }
    if keepOriginalChrCounts {
        for (key, dest) in [("AC", "AC_Orig"), ("AF", "AF_Orig"), ("AN", "AN_Orig")] {
            let k = env.new_string(key)?;
            if !env
                .call_method(vc, "hasAttribute", "(Ljava/lang/String;)Z", &[(&k).into()])?
                .z()?
            {
                continue;
            }
            let v = if keepOriginal || key == "AN" {
                env.call_method(
                    vc,
                    "getAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[(&k).into()],
                )?
                .l()?
            } else {
                let items = env.new_object("java/util/ArrayList", "()V", &[])?;
                for index in indices.iter().copied().filter(|i| *i > 0) {
                    let values = env
                        .call_method(
                            vc,
                            "getAttributeAsList",
                            "(Ljava/lang/String;)Ljava/util/List;",
                            &[(&k).into()],
                        )?
                        .l()?;
                    let item = env
                        .call_method(
                            &values,
                            "get",
                            "(I)Ljava/lang/Object;",
                            &[(index - 1).into()],
                        )?
                        .l()?;
                    env.call_method(&items, "add", "(Ljava/lang/Object;)Z", &[(&item).into()])?;
                    env.delete_local_ref(item)?;
                    env.delete_local_ref(values)?;
                }
                env.call_method(items, "get", "(I)Ljava/lang/Object;", &[0_i32.into()])?
                    .l()?
            };
            let dest = env.new_string(dest)?;
            env.call_method(builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&dest).into(),(&v).into()])?;
        }
    }
    env.call_static_method(
        "htsjdk/variant/variantcontext/VariantContextUtils",
        "calculateChromosomeCounts",
        "(Lhtsjdk/variant/variantcontext/VariantContextBuilder;Z)V",
        &[builder.into(), true.into()],
    )?;
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod annotation_lists {
    use jni::{
        errors::{Error, Result},
        objects::JObject,
        JNIEnv,
    };

    pub fn remapRLengthList<'j>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        indices: &[i32],
        filler: &JObject,
    ) -> Result<JObject<'j>> {
        remapList(env, original, indices, 0, filler)
    }

    pub fn remapALengthList<'j>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        indices: &[i32],
        filler: &JObject,
    ) -> Result<JObject<'j>> {
        remapList(env, original, indices, 1, filler)
    }

    fn remapList<'j>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        indices: &[i32],
        offset: i32,
        filler: &JObject,
    ) -> Result<JObject<'j>> {
        if original.is_null() {
            env.throw_new(
                "java/lang/IllegalArgumentException",
                "Null object is not allowed here.",
            )?;
            return Err(Error::JavaException);
        }
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        for (dest, &old) in indices.iter().skip(offset as usize).enumerate() {
            // A fields omit the reference entry. An absent high index receives the
            // filler; a negative index is still passed to the original List.get.
            let size = env.call_method(original, "size", "()I", &[])?.i()?;
            let mapped;
            let item = if old >= size.wrapping_add(offset) {
                filler
            } else {
                let item = env
                    .call_method(
                        original,
                        "get",
                        "(I)Ljava/lang/Object;",
                        &[old.wrapping_sub(offset).into()],
                    )?
                    .l()?;
                mapped = env.auto_local(item);
                &*mapped
            };
            env.call_method(
                &result,
                "add",
                "(ILjava/lang/Object;)V",
                &[(dest as i32).into(), item.into()],
            )?;
        }
        Ok(result)
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use annotation_lists::{remapALengthList, remapRLengthList};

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

#[cfg(feature = "native-genotypes")]
#[path = "AlleleSubsettingUtils/native.rs"]
mod subset_native;

#[cfg(feature = "native-genotypes")]
#[allow(non_snake_case)]
pub mod native {
    pub use super::subset_native::subsetAlleles;
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    pub(crate) fn subsettedPLIndices(
        ploidy: i32,
        originalCount: i32,
        keep: &[i32],
    ) -> HtsResult<Vec<i32>> {
        Ok(super::subset_native::subsettedPLIndices(ploidy, originalCount, keep)?.indices)
    }

    #[cfg(feature = "jvm-free")]
    pub use super::subset_native::subsetAllelesWithPriors;
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod gvcf {
    use crate::{
        genotype_index_calculator::in_process::indexOfFirstGenotypeWithAllele,
        instance_method::invoke,
    };
    use jni::{
        errors::Error,
        objects::{JIntArray, JObject},
        JNIEnv,
    };

    #[derive(Debug)]
    pub enum MappingError {
        Jni(Error),
        UserException(String),
        BadInput(crate::reference_types::DetailedFailure),
        Java(String),
    }
    impl From<Error> for MappingError {
        fn from(value: Error) -> Self {
            Self::Jni(value)
        }
    }

    pub(crate) fn nonempty(env: &mut JNIEnv, list: &JObject) -> jni::errors::Result<()> {
        let why = if list.is_null() {
            "null"
        } else if invoke!(env, list, "isEmpty", "()Z", &[])?.z()? {
            "empty"
        } else {
            return Ok(());
        };
        env.throw_new(
            "java/lang/IllegalArgumentException",
            format!("The collection is {why}: collection must not be null or empty."),
        )?;
        Err(Error::JavaException)
    }

    pub(crate) fn int_values(env: &mut JNIEnv, arr: &JIntArray) -> jni::errors::Result<Vec<i32>> {
        let mut v = vec![0; env.get_array_length(arr)? as usize];
        env.get_int_array_region(arr, 0, &mut v)?;
        Ok(v)
    }

    fn indexOfBestDel(
        env: &mut JNIEnv,
        alleles: &JObject,
        span: &JObject,
        pls: &JIntArray,
        ploidy: i32,
    ) -> Result<i32, MappingError> {
        let mut best = -1;
        let mut score = i32::MAX;
        for i in 0..invoke!(env, alleles, "size", "()I", &[])?.i()? {
            let a = invoke!(env, alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let a = env.auto_local(a);
            if env.is_same_object(&*a, span)? {
                let index = (indexOfFirstGenotypeWithAllele(env, ploidy, i + 1)
                    .map_err(MappingError::Java)? as i32)
                    .wrapping_sub(1);
                let size = env.get_array_length(pls)?;
                if index < 0 || index >= size {
                    env.throw_new(
                        "java/lang/ArrayIndexOutOfBoundsException",
                        format!("Index {index} out of bounds for length {size}"),
                    )?;
                    return Err(Error::JavaException.into());
                }
                let mut value = [0];
                env.get_int_array_region(pls, index, &mut value)?;
                if value[0] < score {
                    best = i;
                    score = value[0];
                }
            }
        }
        Ok(best)
    }

    // These two identity-sensitive constants belong to the actual HTSJDK
    // class, not to a package name shared by unrelated class loaders.
    fn constants<'j>(env: &mut JNIEnv<'j>) -> jni::errors::Result<(JObject<'j>, JObject<'j>)> {
        use jni::objects::WeakRef;
        use std::sync::OnceLock;
        static FIRST: OnceLock<(WeakRef, WeakRef, WeakRef)> = OnceLock::new();
        let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
        let class = env.auto_local(class);
        if let Some((owner, nonref, span)) = FIRST.get() {
            if owner.is_same_object(env, &*class)? {
                if let (Some(n), Some(s)) = (nonref.upgrade_local(env)?, span.upgrade_local(env)?) {
                    return Ok((n, s));
                }
            }
        }
        let descriptor = "Lhtsjdk/variant/variantcontext/Allele;";
        let nonref = env
            .get_static_field(&*class, "NON_REF_ALLELE", descriptor)?
            .l()?;
        let span = env.get_static_field(&*class, "SPAN_DEL", descriptor)?.l()?;
        if FIRST.get().is_none() {
            if let (Some(c), Some(n), Some(s)) = (
                env.new_weak_ref(&*class)?,
                env.new_weak_ref(&nonref)?,
                env.new_weak_ref(&span)?,
            ) {
                let _ = FIRST.set((c, n, s));
            }
        }
        Ok((nonref, span))
    }

    /// Keep List.indexOf equality distinct from the canonical SPAN_DEL identity
    /// used for tie breaking. Genotype likelihoods belong to this sample only.
    pub fn getIndexesOfRelevantAllelesForGVCF(
        env: &mut JNIEnv,
        remapped: &JObject,
        targets: &JObject,
        position: i32,
        g: &JObject,
        somatic: bool,
    ) -> Result<Vec<i32>, MappingError> {
        AlleleConstants::new(env)?.indices(env, remapped, targets, position, g, somatic)
    }

    // Hoist only immutable HTSJDK singletons across samples at a site.
    // Allele lists, ordering, genotypes and likelihoods are read anew.
    pub(crate) struct AlleleConstants<'j> {
        nonref: jni::objects::AutoLocal<'j, JObject<'j>>,
        span: jni::objects::AutoLocal<'j, JObject<'j>>,
    }
    impl<'j> AlleleConstants<'j> {
        pub(crate) fn non_ref(&self) -> &JObject<'j> {
            &self.nonref
        }
        pub(crate) fn span_del(&self) -> &JObject<'j> {
            &self.span
        }

        pub(crate) fn new(env: &mut JNIEnv<'j>) -> jni::errors::Result<Self> {
            let (n, s) = constants(env)?;
            Ok(Self {
                nonref: env.auto_local(n),
                span: env.auto_local(s),
            })
        }

        pub(crate) fn indices(
            &self,
            env: &mut JNIEnv,
            remapped: &JObject,
            targets: &JObject,
            position: i32,
            g: &JObject,
            somatic: bool,
        ) -> Result<Vec<i32>, MappingError> {
            self.indicesForSample(env, remapped, targets, position, g, somatic)
                .map(|(indices, _)| indices)
        }

        /// Only the SPAN_DEL branch can consult the genotype's PLs.
        /// Report its presence during the existing walk over target alleles.
        pub(crate) fn indicesForSample(
            &self,
            env: &mut JNIEnv,
            remapped: &JObject,
            targets: &JObject,
            position: i32,
            g: &JObject,
            somatic: bool,
        ) -> Result<(Vec<i32>, bool), MappingError> {
            if remapped.is_null() || targets.is_null() {
                nonempty(env, remapped)?;
                nonempty(env, targets)?;
            }
            let nonref = &*self.nonref;
            let span = &*self.span;
            // List.indexOf returns -1 exactly when List.contains is false.
            // Find the fallback and check its presence with the same lookup.
            let fallback = invoke!(
                env,
                remapped,
                "indexOf",
                "(Ljava/lang/Object;)I",
                &[nonref.into()]
            )?
            .i()?;
            // A successful indexOf already establishes non-emptiness. Keep
            // the original validation order on exceptional inputs.
            if fallback == -1 {
                nonempty(env, remapped)?;
                nonempty(env, targets)?;
                let text = invoke!(env, nonref, "toString", "()Ljava/lang/String;", &[])?.l()?;
                let name: String = env.get_string(&text.into())?.into();
                return Err(MappingError::UserException(format!("The list of input alleles must contain {name} as an allele but that is not the case at position {position}; please use the Haplotype Caller with gVCF output to generate appropriate records")));
            }
            let size = invoke!(env, targets, "size", "()I", &[])?.i()?;
            if size == 0 {
                nonempty(env, targets)?;
            }
            let mut mapping = vec![0; size as usize];
            let mut sample_dependent = false;

            for (i, slot) in mapping.iter_mut().enumerate().skip(1) {
                let target = invoke!(
                    env,
                    targets,
                    "get",
                    "(I)Ljava/lang/Object;",
                    &[(i as i32).into()]
                )?
                .l()?;
                let target = env.auto_local(target);
                let spanning = env.is_same_object(&*target, span)? && !somatic;
                sample_dependent |= spanning;
                let index = if spanning
                    && invoke!(env, g, "hasPL", "()Z", &[])?.z()?
                    && env
                        .call_static_method(
                            "java/util/Collections",
                            "frequency",
                            "(Ljava/util/Collection;Ljava/lang/Object;)I",
                            &[remapped.into(), span.into()],
                        )?
                        .i()?
                        > 1
                {
                    let pls = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
                    let pls = env.auto_local(pls);
                    let ploidy = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
                    indexOfBestDel(env, remapped, span, &pls, ploidy)?
                } else {
                    invoke!(
                        env,
                        remapped,
                        "indexOf",
                        "(Ljava/lang/Object;)I",
                        &[(&*target).into()]
                    )?
                    .i()?
                };
                *slot = if index == -1 { fallback } else { index };
            }
            Ok((mapping, sample_dependent))
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use gvcf::{getIndexesOfRelevantAllelesForGVCF, MappingError};
#[cfg(feature = "htsjdk-jni")]
pub(crate) use gvcf::{int_values, nonempty, AlleleConstants};

/// Assignment-independent likelihood and count subsetting for the overload
/// without allele-length annotations. The overlap walker requests a no-call
/// assignment, but PL calculation and SAC processing still happen in GATK.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) mod subset {
    use crate::{
        genotype_allele_counts::GenotypeAlleleCounts,
        genotype_index_calculator::in_process::{alleleCountsToIndex, genotypeCount},
        instance_method::invoke,
        reference_types::{Failure, HtsResult},
    };
    use jni::{
        objects::{JDoubleArray, JIntArray, JObject, JObjectArray},
        JNIEnv,
    };
    use std::collections::BTreeMap;

    const GL: &str = "htsjdk/variant/variantcontext/GenotypeLikelihoods";
    const GB: &str = "htsjdk/variant/variantcontext/GenotypeBuilder";
    const GC: &str = "htsjdk/variant/variantcontext/GenotypesContext";

    pub(crate) enum GenotypeAssignmentMethod {
        SetToNoCall,
        KeepAssignment,
        UsePosteriorProbabilities,
        SetToNoCallNoAnnotations,
        BestMatchToOriginal,
        PreferPLs,
        UsePLsToAssign,
    }

    fn numLikelihoods(env: &mut JNIEnv, n: i32, p: i32) -> HtsResult<i32> {
        Ok(env
            .call_static_method(GL, "numLikelihoods", "(II)I", &[n.into(), p.into()])?
            .i()?)
    }

    pub(crate) fn subsettedPLIndices(env: &mut JNIEnv, p: i32, n: i32, keep: &[u32]) -> HtsResult<Vec<usize>> {
        let mut result = vec![0; numLikelihoods(env, keep.len() as i32, p)? as usize];
        let limit = genotypeCount(env, p, n).map_err(|e| Failure(3, e))?;
        let mut old = GenotypeAlleleCounts::first(p as u32);
        for index in 0..limit {
            if index > 0 {
                old.increase();
            }
            if old.allele_counts().iter().all(|(i, _)| keep.contains(i)) {
                let subset = keep
                    .iter()
                    .enumerate()
                    .map(|(i, &k)| (i as i32, old.allele_count_for(k) as i32));
                let idx = alleleCountsToIndex(env, p, subset).map_err(|e| Failure(3, e))?;
                result[idx as usize] = old.index() as usize;
            }
        }
        Ok(result)
    }

    struct Likelihoods<'j> {
        gl: JDoubleArray<'j>,
        gq: f64,
        assignment_index: Option<i32>,
    }

    fn likelihoods<'j>(
        env: &mut JNIEnv<'j>,
        g: &JObject,
        indices: &[usize],
        expected: i32,
        use_pls: bool,
    ) -> HtsResult<Likelihoods<'j>> {
        let mut assignment_index = None;
        let mut gl = JDoubleArray::default();
        let mut gq = f64::NEG_INFINITY;
        if invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()? {
            let original = invoke!(
                env,
                g,
                "getLikelihoods",
                "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                &[]
            )?
            .l()?;
            let raw = JDoubleArray::from(invoke!(env, &original, "getAsVector", "()[D", &[])?.l()?);
            if env.get_array_length(&raw)? == expected {
                let mut values = vec![0.; expected as usize];
                env.get_double_array_region(&raw, 0, &mut values)?;
                let mut selected = indices.iter().map(|&i| values[i]).collect::<Vec<_>>();
                let mut best = 0;
                for i in 1..selected.len() {
                    if selected[i] > selected[best] {
                        best = i;
                    }
                }
                let max = selected[best];
                selected.iter_mut().for_each(|v| *v -= max);
                // GATK MathUtils.sum is left-to-right. Keep the first maximum
                // and use the scaled log10 values, before rounding to PL.
                if use_pls || selected.iter().sum::<f64>() < SUM_GL_THRESH_NOCALL {
                    assignment_index = Some(best as i32);
                }
                gl = env.new_double_array(selected.len() as i32)?;
                env.set_double_array_region(&gl, 0, &selected)?;
                gq = if selected.len() > 1 {
                    env.call_static_method(
                        GL,
                        "getGQLog10FromLikelihoods",
                        "(I[D)D",
                        &[(best as i32).into(), (&gl).into()],
                    )?
                    .d()?
                } else {
                    invoke!(env, g, "getGQ", "()I", &[])?.i()? as f64 / -10.
                };
            }
        } else if invoke!(env, g, "hasGQ", "()Z", &[])?.z()? {
            gq = -0.1 * invoke!(env, g, "getGQ", "()I", &[])?.i()? as f64;
        }
        Ok(Likelihoods {
            gl,
            gq,
            assignment_index,
        })
    }

    fn getSACs<'j>(env: &mut JNIEnv<'j>, g: &JObject, key: &JObject) -> HtsResult<JIntArray<'j>> {
        let sac = invoke!(
            env,
            g,
            "getExtendedAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[key.into()]
        )?
        .l()?;
        if sac.is_null() {
            return Err(Failure(
                3,
                concat!(
                    "java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because ",
                    "the return value of \"java.util.Map.get(Object)\" is null"
                )
                .into(),
            ));
        }
        if env.is_instance_of(&sac, "[I")? {
            return Ok(sac.into());
        }
        if !env.is_instance_of(&sac, "java/lang/String")? {
            return Err(Failure(
                3,
                "org.broadinstitute.hellbender.exceptions.GATKException: Unexpected SAC type"
                    .into(),
            ));
        }
        let comma = env.new_string(",")?;
        let fields = JObjectArray::from(
            invoke!(
                env,
                &sac,
                "split",
                "(Ljava/lang/String;)[Ljava/lang/String;",
                &[(&comma).into()]
            )?
            .l()?,
        );
        let count = env.get_array_length(&fields)?;
        let array = env.new_int_array(count)?;
        for i in 0..count {
            let field = env.get_object_array_element(&fields, i)?;
            let field = env.auto_local(field);
            let v = env
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&*field).into()],
                )?
                .i()?;
            env.set_int_array_region(&array, i, &[v])?;
        }
        Ok(array)
    }
    fn subsetSACAlleles<'j>(
        env: &mut JNIEnv<'j>,
        g: &JObject,
        key: &JObject,
        n: i32,
        keep: &[u32],
    ) -> HtsResult<JIntArray<'j>> {
        let source = getSACs(env, g, key)?;
        if n == keep.len() as i32 {
            return Ok(source);
        }
        let mut out = Vec::with_capacity(keep.len() * 2);
        let len = env.get_array_length(&source)?;
        for i in (0..n).filter(|&i| keep.contains(&(i as u32))) {
            for j in [2 * i, 2 * i + 1] {
                if j >= len {
                    return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {j} out of bounds for length {len}")));
                }
                let mut x = [0];
                env.get_int_array_region(&source, j, &mut x)?;
                out.push(x[0]);
            }
        }
        let array = env.new_int_array(out.len() as i32)?;
        env.set_int_array_region(&array, 0, &out)?;
        Ok(array)
    }

    use crate::gatk_variant_context_utils::germline::{self, AlleleList};
    const SUM_GL_THRESH_NOCALL: f64 = -0.1;

    struct Assignment<'a, 'j> {
        gpc: Option<&'a crate::genotype_prior_calculator::GenotypePriorCalculator>,
        method: GenotypeAssignmentMethod,
        targets: &'a JObject<'a>,
        linked: AlleleList<'j>,
        non_ref: i32,
    }

    impl Assignment<'_, '_> {
        fn makeGenotypeCall(
            &self,
            env: &mut JNIEnv,
            gb: &JObject,
            ploidy: i32,
            original: &JObject,
            likelihoods: &Likelihoods,
        ) -> HtsResult<()> {
            if matches!(self.method, GenotypeAssignmentMethod::SetToNoCall) {
                return Ok(germline::set_no_call(env,gb,ploidy)?);
            }
            if matches!(self.method, GenotypeAssignmentMethod::BestMatchToOriginal) {
                let view = crate::genotype_gvcfs_engine::GenotypeView::new(env, original)?;
                return Ok(germline::makeGenotypeCall(
                    env,
                    ploidy,
                    gb,
                    true,
                    self.targets,
                    &view,
                    &self.linked,
                )?);
            }
            if invoke!(env, original, "getGQ", "()I", &[])?.i()? == 0
                && germline::clearIfNoData(env, gb, original, ploidy)?
            {
                return Ok(());
            }
            match self.method {
                GenotypeAssignmentMethod::BestMatchToOriginal | GenotypeAssignmentMethod::SetToNoCall => unreachable!(),
                GenotypeAssignmentMethod::KeepAssignment => {}
                GenotypeAssignmentMethod::UsePosteriorProbabilities => {
                    if let Some(gpc) = self.gpc {
                        return crate::gatk_variant_context_utils::posterior::makeGenotypeCall(
                            env, ploidy, gb, &likelihoods.gl, self.targets, gpc,
                        );
                    }
                    use crate::java_stack_trace::Site;
                    let mut error = crate::reference_types::Failure(3,
                        "org.broadinstitute.hellbender.exceptions.GATKException: cannot uses posteriors without an genotype prior calculator present".into());
                    const OWNER:&str="org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils";
                    for frame in [
                        Site::new("org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils","makeGenotypeCall","GATKVariantContextUtils.java",373),
                        Site::new(OWNER,"subsetAlleles","AlleleSubsettingUtils.java",133),
                        Site::new(OWNER,"subsetAlleles","AlleleSubsettingUtils.java",48),
                    ]{error=frame.native(error);}
                    return Err(error);
                }
                GenotypeAssignmentMethod::PreferPLs | GenotypeAssignmentMethod::UsePLsToAssign => {
                    let Some(index) = likelihoods.assignment_index else {
                        let old =
                            invoke!(env, original, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
                        let called =
                            germline::bestMatchToOriginalGT(env, self.targets, &old, &self.linked)?;
                        invoke!(
                            env,
                            gb,
                            "alleles",
                            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&called).into()]
                        )?;
                        return Ok(());
                    };
                    let counts = crate::genotypes_cache::get(ploidy, index)
                        .map_err(|e| Failure(3, e.into()))?;
                    let has_nonref =
                        self.non_ref >= 0 && counts.allele_count_for(self.non_ref as u32) > 0;
                    let calls =
                        if has_nonref || (index == 0 && likelihoods.gq > SUM_GL_THRESH_NOCALL) {
                            let allele = if has_nonref {
                                invoke!(
                                    env,
                                    self.targets,
                                    "get",
                                    "(I)Ljava/lang/Object;",
                                    &[0.into()]
                                )?
                                .l()?
                            } else {
                                env.get_static_field(
                                    "htsjdk/variant/variantcontext/Allele",
                                    "NO_CALL",
                                    "Lhtsjdk/variant/variantcontext/Allele;",
                                )?
                                .l()?
                            };
                            env.call_static_method(
                                "java/util/Collections",
                                "nCopies",
                                "(ILjava/lang/Object;)Ljava/util/List;",
                                &[ploidy.into(), (&allele).into()],
                            )?
                            .l()?
                        } else {
                            asAlleleList(env, &counts, self.targets, ploidy)?
                        };
                    invoke!(
                        env,
                        gb,
                        "alleles",
                        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&calls).into()]
                    )?;
                    if has_nonref {
                        let zeros = env.new_int_array(env.get_array_length(&likelihoods.gl)?)?;
                        invoke!(
                            env,
                            gb,
                            "PL",
                            "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&zeros).into()]
                        )?;
                        invoke!(
                            env,
                            gb,
                            "log10PError",
                            "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[0.0_f64.into()]
                        )?;
                    }
                    // An informative scaled vector always contains more than one value.
                    invoke!(
                        env,
                        gb,
                        "log10PError",
                        "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[likelihoods.gq.into()]
                    )?;
                }
                GenotypeAssignmentMethod::SetToNoCallNoAnnotations => {
                    crate::gatk_variant_context_utils::germline::set_no_call(env, gb, ploidy)?;
                    invoke!(
                        env,
                        gb,
                        "noGQ",
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[]
                    )?;
                    invoke!(
                        env,
                        gb,
                        "noAD",
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[]
                    )?;
                    invoke!(
                        env,
                        gb,
                        "noPL",
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[]
                    )?;
                    invoke!(
                        env,
                        gb,
                        "noAttributes",
                        "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[]
                    )?;
                }
            }
            Ok(())
        }
    }

    pub(crate) fn asAlleleList<'j>(
        env: &mut JNIEnv<'j>,
        counts: &GenotypeAlleleCounts,
        targets: &JObject,
        ploidy: i32,
    ) -> HtsResult<JObject<'j>> {
        if let [(index, _)] = counts.allele_counts() {
            let a = invoke!(
                env,
                targets,
                "get",
                "(I)Ljava/lang/Object;",
                &[(*index as i32).into()]
            )?
            .l()?;
            return Ok(env
                .call_static_method(
                    "java/util/Collections",
                    "nCopies",
                    "(ILjava/lang/Object;)Ljava/util/List;",
                    &[ploidy.into(), (&a).into()],
                )?
                .l()?);
        }
        let list = env.new_object("java/util/ArrayList", "(I)V", &[ploidy.into()])?;
        for &(index, repeats) in counts.allele_counts() {
            let a = invoke!(
                env,
                targets,
                "get",
                "(I)Ljava/lang/Object;",
                &[(index as i32).into()]
            )?
            .l()?;
            let a = env.auto_local(a);
            for _ in 0..repeats {
                invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[(&*a).into()])?;
            }
        }
        Ok(list)
    }

    fn getNewAlleleBasedReadCountAnnotation<'j>(
        env: &mut JNIEnv<'j>,
        keep: &[u32],
        non_ref: i32,
        source: &JIntArray,
    ) -> HtsResult<JIntArray<'j>> {
        let mut old = vec![0; env.get_array_length(source)? as usize];
        env.get_int_array_region(source, 0, &mut old)?;
        let mut values = Vec::with_capacity(keep.len());
        for &index in keep {
            values.push(*old.get(index as usize).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",old.len())))?);
        }
        if non_ref >= 0 {
            values[non_ref as usize] = 0;
        }
        let ad = env.new_int_array(values.len() as i32)?;
        env.set_int_array_region(&ad, 0, &values)?;
        Ok(ad)
    }

    pub(crate) fn callFromLikelihoods(
        env: &mut JNIEnv,
        gb: &JObject,
        v: &JObject,
        g: &JObject,
    ) -> HtsResult<()> {
        let p = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
        let likelihoods = invoke!(
            env,
            g,
            "getLikelihoods",
            "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
            &[]
        )?
        .l()?;
        if likelihoods.is_null() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.GenotypeLikelihoods.getAsVector()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getLikelihoods()\" is null".into()));
        }
        let gl = JDoubleArray::from(invoke!(env, likelihoods, "getAsVector", "()[D", &[])?.l()?);
        let targets = invoke!(env, v, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let mut values = vec![0.; env.get_array_length(&gl)? as usize];
        env.get_double_array_region(&gl, 0, &mut values)?;
        let mut index = 0;
        for i in 1..values.len() {
            if values[i] > values[index] {
                index = i
            }
        }
        let gq = env
            .call_static_method(
                GL,
                "getGQLog10FromLikelihoods",
                "(I[D)D",
                &[(index as i32).into(), (&gl).into()],
            )?
            .d()?;
        let linked = AlleleList::new(env)?;
        let non = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NON_REF_ALLELE",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let non_ref = invoke!(
            env,
            &targets,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&non).into()]
        )?
        .i()?;
        let assign = Assignment {
            gpc: None,
            method: GenotypeAssignmentMethod::UsePLsToAssign,
            targets: &targets,
            linked,
            non_ref,
        };
        assign.makeGenotypeCall(
            env,
            gb,
            p,
            g,
            &Likelihoods {
                gl,
                gq,
                assignment_index: Some(index as i32),
            },
        )
    }

    fn subsetAttributes(
        env: &mut JNIEnv,
        attrs: &JObject,
        annotations: &[String],
        keep: &[u32],
        non_ref: i32,
    ) -> HtsResult<Vec<String>> {
        let mut removed = Vec::new();
        if annotations.is_empty() {
            return Ok(removed);
        }
        let keys = invoke!(env, attrs, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let k = jni::objects::JString::from(
                invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?,
            );
            let name: String = env.get_string(&k)?.into();
            if !annotations.contains(&name) {
                continue;
            }
            if matches!(name.as_str(), "F1R2" | "F2R1") {
                let original = invoke!(
                    env,
                    attrs,
                    "get",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&k).into()]
                )?
                .l()?;
                let comma = env.new_string(",")?;
                let fields = JObjectArray::from(
                    invoke!(
                        env,
                        original,
                        "split",
                        "(Ljava/lang/String;)[Ljava/lang/String;",
                        &[(&comma).into()]
                    )?
                    .l()?,
                );
                let n = env.get_array_length(&fields)?;
                let old = env.new_int_array(n)?;
                for i in 0..n {
                    let f = env.get_object_array_element(&fields, i)?;
                    let x = env
                        .call_static_method(
                            "java/lang/Integer",
                            "parseInt",
                            "(Ljava/lang/String;)I",
                            &[(&f).into()],
                        )?
                        .i()?;
                    env.set_int_array_region(&old, i, &[x])?;
                }
                let new = getNewAlleleBasedReadCountAnnotation(env, keep, non_ref, &old)?;
                invoke!(
                    env,
                    attrs,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&k).into(), (&new).into()]
                )?;
            } else {
                removed.push(name)
            }
        }
        for name in &removed {
            let k = env.new_string(name)?;
            invoke!(
                env,
                attrs,
                "remove",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&k).into()]
            )?;
        }
        Ok(removed)
    }

    pub(crate) fn subsetAlleles<'j>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        default_ploidy: i32,
        alleles: &JObject,
        targets: &JObject,
        assignment: GenotypeAssignmentMethod,
    ) -> HtsResult<JObject<'j>> {
        subsetAllelesWithAnnotations::<false>(
            env,
            original,
            default_ploidy,
            alleles,
            targets,
            assignment,
            &[],
        )
    }
    pub(crate) fn subsetAllelesWithAnnotations<'j, const REBLOCK: bool>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        default_ploidy: i32,
        alleles: &JObject,
        targets: &JObject,
        assignment: GenotypeAssignmentMethod,
        allele_annotations: &[String],
    ) -> HtsResult<JObject<'j>> {
        subsetAllelesWithCalculator::<REBLOCK>(
            env, original, default_ploidy, alleles, targets, assignment, allele_annotations, None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn subsetAllelesWithCalculator<'j, const REBLOCK: bool>(
        env: &mut JNIEnv<'j>,
        original: &JObject,
        default_ploidy: i32,
        alleles: &JObject,
        targets: &JObject,
        assignment: GenotypeAssignmentMethod,
        allele_annotations: &[String],
        gpc: Option<&crate::genotype_prior_calculator::GenotypePriorCalculator>,
    ) -> HtsResult<JObject<'j>> {
        let invalid = |msg: &str| Failure(3, format!("java.lang.IllegalArgumentException: {msg}"));
        if original.is_null() {
            return Err(invalid("original GenotypesContext must not be null"));
        }
        if targets.is_null() {
            return Err(invalid("allelesToKeep is null"));
        }
        if invoke!(env, targets, "isEmpty", "()Z", &[])?.z()? {
            return Err(invalid(
                "The collection is empty: must keep at least one allele",
            ));
        }
        let first = invoke!(env, targets, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
        if !invoke!(env, &first, "isReference", "()Z", &[])?.z()? {
            return Err(invalid("First allele must be the reference allele"));
        }
        let count = invoke!(env, original, "size", "()I", &[])?.i()?;
        let result = env
            .call_static_method(
                GC,
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[count.into()],
            )?
            .l()?;
        let n = invoke!(env, alleles, "size", "()I", &[])?.i()?;
        let mut keep = Vec::new();
        for i in 0..invoke!(env, targets, "size", "()I", &[])?.i()? {
            let a = invoke!(env, targets, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let a = env.auto_local(a);
            keep.push(
                invoke!(
                    env,
                    alleles,
                    "indexOf",
                    "(Ljava/lang/Object;)I",
                    &[(&*a).into()]
                )?
                .i()? as u32,
            );
        }
        if keep.contains(&u32::MAX) {
            return Err(invalid(
                "target allele list is not a permutation of the original allele list",
            ));
        }
        let nonref = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NON_REF_ALLELE",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let non_ref = invoke!(
            env,
            targets,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&nonref).into()]
        )?
        .i()?;
        let assignment = Assignment {
            gpc,
            method: assignment,
            targets,
            linked: AlleleList::new(env)?,
            non_ref,
        };
        let mut by_ploidy = BTreeMap::new();
        let sac = env.new_string("SAC")?;
        let keys = [
            env.new_string("PP")?,
            env.new_string("GP")?,
            env.new_string("PG")?,
        ];
        let it = invoke!(env, original, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(48, |env| -> HtsResult<()> {
                let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let actual = invoke!(env, &g, "getPloidy", "()I", &[])?.i()?;
                let p = if actual > 0 { actual } else { default_ploidy };
                if let std::collections::btree_map::Entry::Vacant(e) = by_ploidy.entry(p) {
                    e.insert(subsettedPLIndices(env, p, n, &keep)?);
                }
                let expected = numLikelihoods(env, n, p)?;
                let likelihoods = likelihoods(
                    env, &g, &by_ploidy[&p], expected,
                    matches!(assignment.method, GenotypeAssignmentMethod::UsePLsToAssign),
                )?;
                let gb = env.new_object(
                    GB,
                    "(Lhtsjdk/variant/variantcontext/Genotype;)V",
                    &[(&g).into()],
                )?;
                let original_attrs =
                    invoke!(env, &g, "getExtendedAttributes", "()Ljava/util/Map;", &[])?.l()?;
                let attrs = env.new_object(
                    "java/util/HashMap",
                    "(Ljava/util/Map;)V",
                    &[(&original_attrs).into()],
                )?;
                for key in &keys {
                    invoke!(
                        env,
                        &attrs,
                        "remove",
                        "(Ljava/lang/Object;)Ljava/lang/Object;",
                        &[key.into()]
                    )?;
                }
                let mut removed = if REBLOCK {
                    subsetAttributes(env, &attrs, allele_annotations, &keep, non_ref)?
                } else {
                    Vec::new()
                };
                invoke!(
                    env,
                    &gb,
                    "noPL",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?;
                invoke!(
                    env,
                    &gb,
                    "noGQ",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?;
                invoke!(
                    env,
                    &gb,
                    "noAttributes",
                    "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[]
                )?;
                invoke!(
                    env,
                    &gb,
                    "attributes",
                    "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&attrs).into()]
                )?;
                let gq=likelihoods.gq;
                if gq != f64::NEG_INFINITY && invoke!(env, &g, "hasGQ", "()Z", &[])?.z()? {
                    invoke!(
                        env,
                        &gb,
                        "log10PError",
                        "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[gq.into()]
                    )?;
                }
                invoke!(
                    env,
                    &gb,
                    "PL",
                    "([D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&likelihoods.gl).into()]
                )?;
                assignment.makeGenotypeCall(env,&gb,actual,&g,&likelihoods)?;
                if invoke!(
                    env,
                    &g,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&sac).into()]
                )?
                .z()?
                {
                    let value = subsetSACAlleles(env, &g, &sac, n, &keep)?;
                    invoke!(
                        env,
                        &gb,
                        "attribute",
                        "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&sac).into(), (&value).into()]
                    )?;
                }
                if invoke!(env, &g, "hasAD", "()Z", &[])?.z()? {
                    let shallow = invoke!(
                        env,
                        &gb,
                        "makeWithShallowCopy",
                        "()Lhtsjdk/variant/variantcontext/Genotype;",
                        &[]
                    )?
                    .l()?;
                    if invoke!(env, &shallow, "hasAD", "()Z", &[])?.z()?{
                        let old=JIntArray::from(invoke!(env,&g,"getAD","()[I",&[])?.l()?);
                        let ad=getNewAlleleBasedReadCountAnnotation(env,&keep,non_ref,&old)?;
                        invoke!(env,&gb,"AD","([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&ad).into()])?;
                        if REBLOCK && allele_annotations.iter().any(|k| k == "AF") {
                            let key = env.new_string("AF")?;
                            if invoke!(
                                env,
                                &g,
                                "hasExtendedAttribute",
                                "(Ljava/lang/String;)Z",
                                &[(&key).into()]
                            )?
                            .z()?
                            {
                                removed.retain(|x| x != "AF");
                                let mut values = vec![0; env.get_array_length(&ad)? as usize];
                                env.get_int_array_region(&ad, 0, &mut values)?;
                                let values = values.into_iter().map(f64::from).collect::<Vec<_>>();
                                let af = crate::math_utils::normalizeSumToOne(env, &values)?;
                                let arr = env.new_double_array(af.len() as i32 - 1)?;
                                env.set_double_array_region(&arr, 0, &af[1..])?;
                                invoke!(env,&gb,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&arr).into()])?;
                            }
                        }
                    }
                }
                if REBLOCK && !removed.is_empty() {
                    use std::sync::atomic::{AtomicBool, Ordering};
                    static WARNED: AtomicBool = AtomicBool::new(false);
                    if !WARNED.swap(true, Ordering::Relaxed) {
                        crate::logging_utils::log(env,"org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils","warn",&format!("The following attributes have been removed at sites where alleles were subset: {}",removed.join(",")))?;
                    }
                }
                let item = invoke!(
                    env,
                    &gb,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/Genotype;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    &result,
                    "add",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                    &[(&item).into()]
                )?;
                Ok(())
            })?;
        }
        Ok(result)
    }
}

/// The two assignments requested by GenotypeGVCFs during allele reduction
/// and final calling. Neither branch consults a genotype prior calculator.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn subsetAlleles<'j>(
    env: &mut jni::JNIEnv<'j>,
    vc: &jni::objects::JObject,
    defaultPloidy: i32,
    keep: &jni::objects::JObject,
    bestMatchToOriginal: bool,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use subset::GenotypeAssignmentMethod::*;
    let method = if bestMatchToOriginal { BestMatchToOriginal } else { PreferPLs };
    subsetAllelesWithMethod(env, vc, defaultPloidy, keep, method)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn subsetAllelesWithMethod<'j>(
    env: &mut jni::JNIEnv<'j>,
    vc: &jni::objects::JObject,
    defaultPloidy: i32,
    keep: &jni::objects::JObject,
    method: subset::GenotypeAssignmentMethod,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::instance_method::invoke;
    env.with_local_frame_returning_local(32, |env| {
        let genotypes = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        subset::subsetAlleles(env, &genotypes, defaultPloidy, &alleles, keep, method)
    })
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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn calculateMostLikelyAlleles<'j>(
    env: &mut jni::JNIEnv<'j>,
    vc: &jni::objects::JObject,
    defaultPloidy: i32,
    numAltAllelesToKeep: i32,
    ensureReturnContainsAlt: bool,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::{
        instance_method::invoke,
        reference_types::{Failure, HtsResult},
    };
    use jni::objects::{JDoubleArray, JObject};
    let invalid = |msg: String| Failure(3, format!("java.lang.IllegalArgumentException: {msg}"));
    if vc.is_null() {
        return Err(invalid("vc is null".into()));
    }
    if defaultPloidy <= 0 {
        return Err(invalid(format!(
            "default ploidy must be > 0 but defaultPloidy={defaultPloidy}"
        )));
    }
    if numAltAllelesToKeep <= 0 {
        return Err(invalid(format!(
            "numAltAllelesToKeep must be > 0, but numAltAllelesToKeep={numAltAllelesToKeep}"
        )));
    }
    env.with_local_frame_returning_local(24, |env| -> HtsResult<JObject<'_>> {
        let nr = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NON_REF_ALLELE",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let symbolic = invoke!(
            env,
            vc,
            "hasAllele",
            "(Lhtsjdk/variant/variantcontext/Allele;)Z",
            &[(&nr).into()]
        )?
        .z()?;
        let n = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?;
        if numAltAllelesToKeep >= n - if symbolic { 2 } else { 1 } {
            return Ok(invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?);
        }
        let mut sums = vec![0.; n as usize];
        let genotypes = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let ordered = invoke!(
            env,
            &genotypes,
            "iterateInSampleNameOrder",
            "()Ljava/lang/Iterable;",
            &[]
        )?
        .l()?;
        crate::genotyping_engine::forEach(env, &ordered, |env, g| {
            let gl = invoke!(
                env,
                g,
                "getLikelihoods",
                "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                &[]
            )?
            .l()?;
            if gl.is_null() {
                return Ok(());
            }
            let gl = env.auto_local(gl);
            let array = invoke!(env, &gl, "getAsVector", "()[D", &[])?.l()?;
            let array = env.auto_local(JDoubleArray::from(array));
            let len = env.get_array_length(&*array)?;
            if len == 0 {
                return Err(invalid("array may not be empty".into()));
            }
            if len == 1 && ensureReturnContainsAlt {
                return Err(Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1"
                        .into(),
                ));
            }
            let mut values = vec![0.0; len as usize];
            env.get_double_array_region(&*array, 0, &mut values)?;
            let ploidy = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
            add_likelihood(
                &mut sums,
                &values,
                ploidy,
                defaultPloidy,
                ensureReturnContainsAlt,
            )?;
            Ok(())
        })?;
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let idx = invoke!(
            env,
            &alleles,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&nr).into()]
        )?
        .i()?;
        let keep = rank_alternates(
            n as usize,
            usize::try_from(idx).ok(),
            numAltAllelesToKeep as usize,
            &sums,
        )?;
        let selected = env.new_object("java/util/ArrayList", "()V", &[])?;
        for i in 0..n {
            if i == 0 || i == idx || keep.binary_search(&(i as usize)).is_ok() {
                let a = invoke!(env, &alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let a = env.auto_local(a);
                invoke!(
                    env,
                    &selected,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*a).into()]
                )?;
            }
        }
        Ok(selected)
    })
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

#[cfg(feature = "htsjdk-jni")]
pub(crate) use somatic::{
    filterToMaxNumberOfAltAllelesBasedOnScores, subsetAD, subsetSomaticAlleles,
};

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod somatic {
    use super::{generateAD, int_values, rank_alternates};
    use crate::{
        genotype_gvcfs_engine::{builder, make},
        instance_method::invoke,
        reference_confidence_variant_context_merger::generateAnnotationValueVector,
        reference_types::{Failure, HtsResult},
        variant_context_getters::attributeToList,
    };
    use jni::{
        objects::{JIntArray, JObject},
        JNIEnv,
    };
    pub(crate) fn subsetAD(
        env: &mut JNIEnv,
        g: &JObject,
        gb: &JObject,
        indices: &[i32],
    ) -> HtsResult<()> {
        let ad = JIntArray::from(invoke!(env, g, "getAD", "()[I", &[])?.l()?);
        if ad.is_null() {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        }
        let selected =
            generateAD(&int_values(env, &ad)?, indices).map_err(|err| Failure(3, err))?;
        let arr = env.new_int_array(selected.len() as i32)?;
        env.set_int_array_region(&arr, 0, &selected)?;
        invoke!(
            env,
            gb,
            "AD",
            "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&arr).into()]
        )?;
        Ok(())
    }

    pub(crate) fn filterToMaxNumberOfAltAllelesBasedOnScores<'j>(
        env: &mut JNIEnv<'j>,
        limit: i32,
        alleles: &JObject,
        scores: &[f64],
    ) -> HtsResult<JObject<'j>> {
        let symbol = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NON_REF_ALLELE",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let fallback = invoke!(
            env,
            alleles,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&symbol).into()]
        )?
        .i()?;
        let n = invoke!(env, alleles, "size", "()I", &[])?.i()?;
        if limit < 0 {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {limit}"),
            ));
        }
        let keep = rank_alternates(
            n as usize,
            usize::try_from(fallback).ok(),
            limit as usize,
            scores,
        )
        .map_err(|e| Failure(3, e.into()))?;
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        for i in 0..n {
            if i == 0 || i == fallback || keep.binary_search(&(i as usize)).is_ok() {
                let a = invoke!(env, alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                invoke!(env, &result, "add", "(Ljava/lang/Object;)Z", &[(&a).into()])?;
                env.delete_local_ref(a)?;
            }
        }
        Ok(result)
    }

    pub(crate) fn subsetSomaticAlleles<'j>(
        env: &mut JNIEnv<'j>,
        outputHeader: &JObject,
        originalGs: &JObject,
        allelesToKeep: &JObject,
        relevantIndices: &[i32],
    ) -> HtsResult<JObject<'j>> {
        let n = invoke!(env, originalGs, "size", "()I", &[])?.i()?;
        let newGTs = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[n.into()],
            )?
            .l()?;
        let it = invoke!(env, originalGs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let noCall = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "NO_CALL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(48,|env|->HtsResult<()>{
       let g=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
       let gb=builder(env,&g)?;
       invoke!(env,&gb,"noAttributes","()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[])?;
       let original=invoke!(env,&g,"getAlleles","()Ljava/util/List;",&[])?.l()?;
       let keepGTAlleles=env.new_object("java/util/ArrayList","(Ljava/util/Collection;)V",&[(&original).into()])?;
       let ploidy=invoke!(env,&keepGTAlleles,"size","()I",&[])?.i()?;
       for i in 0..ploidy{
         let a=invoke!(env,&keepGTAlleles,"get","(I)Ljava/lang/Object;",&[i.into()])?.l()?;
         if !invoke!(env,allelesToKeep,"contains","(Ljava/lang/Object;)Z",&[(&a).into()])?.z()?{
           let first=invoke!(env,&keepGTAlleles,"indexOf","(Ljava/lang/Object;)I",&[(&a).into()])?.i()?;
           invoke!(env,&keepGTAlleles,"set","(ILjava/lang/Object;)Ljava/lang/Object;",&[first.into(),(&noCall).into()])?;
         }
         env.delete_local_ref(a)?;
       }
       invoke!(env,&gb,"alleles","(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&keepGTAlleles).into()])?;
       subsetAD(env,&g,&gb,relevantIndices)?;
       let attrs=invoke!(env,&g,"getExtendedAttributes","()Ljava/util/Map;",&[])?.l()?;
       let keys=invoke!(env,&attrs,"keySet","()Ljava/util/Set;",&[])?.l()?;
       let ki=invoke!(env,&keys,"iterator","()Ljava/util/Iterator;",&[])?.l()?;
       while invoke!(env,&ki,"hasNext","()Z",&[])?.z()?{
         env.with_local_frame(24,|env|->HtsResult<()>{
           let key=invoke!(env,&ki,"next","()Ljava/lang/Object;",&[])?.l()?;
           let line=invoke!(env,outputHeader,"getFormatHeaderLine","(Ljava/lang/String;)Lhtsjdk/variant/vcf/VCFFormatHeaderLine;",&[(&key).into()])?.l()?;
           if line.is_null(){
             let site=crate::java_stack_trace::Site::new(
                 "org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils",
                 "subsetSomaticAlleles","AlleleSubsettingUtils.java",205,
             );
             let e=crate::numt_diagnostics::native_error(env,"java.lang.NullPointerException","java/lang/NullPointerException",
               "Cannot invoke \"htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()\" because \"headerLine\" is null",&[site])?;
             return Err(e);
           }
           let count=invoke!(env,&line,"getCountType","()Lhtsjdk/variant/vcf/VCFHeaderLineCount;",&[])?.l()?;
           let attr=invoke!(env,&g,"getAnyAttribute","(Ljava/lang/String;)Ljava/lang/Object;",&[(&key).into()])?.l()?;
           let list=attributeToList(env,&attr)?;
           let value=generateAnnotationValueVector(env,&count,&list,relevantIndices)?;
           invoke!(env,&gb,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&value).into()])?;
           Ok(())
         })?;
       }
       let gt=make(env,&gb)?;
       invoke!(env,&newGTs,"add","(Ljava/lang/Object;)Z",&[(&gt).into()])?;
       Ok(())
     })?;
        }
        Ok(newGTs)
    }
}

/// The six-argument subsetAlleles overload with USE_POSTERIOR_PROBABILITIES.
/// A missing calculator is diagnosed at assignment time, after the no-data check.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn subsetAllelesWithPriors<'j>(
    env: &mut jni::JNIEnv<'j>,
    originalGs: &jni::objects::JObject,
    defaultPloidy: i32,
    originalAlleles: &jni::objects::JObject,
    allelesToKeep: &jni::objects::JObject,
    gpc: Option<&crate::genotype_prior_calculator::GenotypePriorCalculator>,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    env.with_local_frame_returning_local(32, |env| {
        subset::subsetAllelesWithCalculator::<false>(
            env,
            originalGs,
            defaultPloidy,
            originalAlleles,
            allelesToKeep,
            subset::GenotypeAssignmentMethod::UsePosteriorProbabilities,
            &[],
            gpc,
        )
    })
}
