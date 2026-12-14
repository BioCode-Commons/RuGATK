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
