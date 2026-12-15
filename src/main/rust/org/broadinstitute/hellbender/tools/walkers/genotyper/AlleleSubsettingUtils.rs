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
        let ploidy = if sample.ploidy > 0 {
            sample.ploidy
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
    }
    Ok(sums)
}

/// Select the highest scoring proper alternates, retaining reference and `<NON_REF>`
/// in their original positions. Equal scores are resolved by input order.
pub fn filter_to_max_number_of_alt_alleles_based_on_scores<'a, A: AsRef<str>>(
    num_alt_alleles_to_keep: usize,
    alleles: &'a [A],
    likelihood_sums: &[f64],
) -> Result<Vec<&'a A>, &'static str> {
    let non_ref = alleles.iter().position(|a| a.as_ref() == "<NON_REF>");
    let mut alternatives: Vec<_> = (1..alleles.len()).filter(|&i| Some(i) != non_ref).collect();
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
        Java(String),
    }
    impl From<Error> for MappingError {
        fn from(value: Error) -> Self {
            Self::Jni(value)
        }
    }

    fn nonempty(env: &mut JNIEnv, list: &JObject) -> jni::errors::Result<()> {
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
                let index = if env.is_same_object(&*target, span)?
                    && !somatic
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
            Ok(mapping)
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use gvcf::{getIndexesOfRelevantAllelesForGVCF, MappingError};
#[cfg(feature = "htsjdk-jni")]
pub(crate) use gvcf::{int_values, AlleleConstants};
