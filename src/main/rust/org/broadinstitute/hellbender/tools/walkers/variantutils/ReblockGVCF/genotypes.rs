//! Likelihood and posterior based genotype selection.
use super::*;
pub(super) fn ploidy(e: &mut JNIEnv, g: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, g, "getPloidy", "()I", &[])?.i()?)
}
pub(super) fn setGQ(e: &mut JNIEnv, b: &JObject, x: i32) -> HtsResult<()> {
    invoke!(
        e,
        b,
        "GQ",
        "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[x.into()]
    )?;
    Ok(())
}
pub(super) fn setPL(e: &mut JNIEnv, b: &JObject, x: &[i32]) -> HtsResult<()> {
    let a = e.new_int_array(x.len() as i32)?;
    e.set_int_array_region(&a, 0, x)?;
    invoke!(
        e,
        b,
        "PL",
        "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[(&a).into()]
    )?;
    Ok(())
}
pub(super) fn setDP(e: &mut JNIEnv, b: &JObject, x: i32) -> HtsResult<()> {
    invoke!(
        e,
        b,
        "DP",
        "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[x.into()]
    )?;
    Ok(())
}
pub(super) fn setRef(e: &mut JNIEnv, b: &JObject, n: i32, a: &JObject) -> HtsResult<()> {
    let list = e
        .call_static_method(
            "java/util/Collections",
            "nCopies",
            "(ILjava/lang/Object;)Ljava/util/List;",
            &[n.into(), a.into()],
        )?
        .l()?;
    invoke!(
        e,
        b,
        "alleles",
        "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[(&list).into()]
    )?;
    Ok(())
}
pub(super) fn secondSmallestMinusSmallest(values: &[i32]) -> i32 {
    if values.len() < 2 {
        return 0;
    }
    let mut a = values[0];
    let mut b = i32::MAX;
    for &x in &values[1..] {
        if x < a {
            b = a;
            a = x
        } else if x < b {
            b = x
        }
    }
    b.wrapping_sub(a)
}
pub(super) fn ints(e: &mut JNIEnv, a: &JIntArray) -> HtsResult<Vec<i32>> {
    let mut values = vec![0; e.get_array_length(a)? as usize];
    e.get_int_array_region(a, 0, &mut values)?;
    Ok(values)
}
pub(super) fn readPL(e: &mut JNIEnv, g: &JObject) -> HtsResult<Option<Vec<i32>>> {
    let a = JIntArray::from(invoke!(e, g, "getPL", "()[I", &[])?.l()?);
    if a.is_null() {
        return Ok(None);
    }
    Ok(Some(ints(e, &a)?))
}
pub(super) fn element(x: &[i32], i: usize) -> HtsResult<i32> {
    x.get(i).copied().ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                x.len()
            ),
        )
    })
}
fn zeroPL(e: &mut JNIEnv, g: &JObject) -> HtsResult<Vec<i32>> {
    let p = ploidy(e, g)?;
    let n = e
        .call_static_method(GL, "numLikelihoods", "(II)I", &[2.into(), p.into()])?
        .i()?;
    Ok(vec![0; n as usize])
}
fn finalAlleles<'j>(
    e: &mut JNIEnv<'j>,
    v: &JObject,
    g: &JObject,
    x: &[i32],
) -> HtsResult<JObject<'j>> {
    let i = x
        .iter()
        .enumerate()
        .min_by_key(|(_, val)| **val)
        .map(|(i, _)| i as i32)
        .ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: array must not be empty".into(),
            )
        })?;
    let p = ploidy(e, g)?;
    let counts = crate::genotypes_cache::get(p, i).map_err(|s| Failure(3, s.into()))?;
    let a = alleles(e, v)?;
    subset::asAlleleList(e, &counts, &a, p)
}
fn bestAlt<'j>(e: &mut JNIEnv<'j>, v: &JObject, g: &JObject, keep: bool) -> HtsResult<JObject<'j>> {
    let p = ploidy(e, g)?;
    let list = sub::calculateMostLikelyAlleles(e, v, p, 1, keep)?;
    for i in 0..size(e, &list)? {
        let a = get(e, &list, i)?;
        if !invoke!(e, &a, "isReference", "()Z", &[])?.z()? {
            return Ok(a);
        }
    }
    nr(e)
}
impl ReblockGVCF<'_> {
    fn posteriors<'a>(&'a self, e: &mut JNIEnv, g: &JObject) -> HtsResult<Option<&'a str>> {
        if let Some(key) = self.options.posteriorsKey.as_deref() {
            let k = e.new_string(key)?;
            if invoke!(
                e,
                g,
                "hasExtendedAttribute",
                "(Ljava/lang/String;)Z",
                &[(&k).into()]
            )?
            .z()?
            {
                return Ok(Some(key));
            }
        }
        Ok(None)
    }
    pub(super) fn getGenotypePosteriorsOtherwiseLikelihoods(
        &self,
        e: &mut JNIEnv,
        g: &JObject,
    ) -> HtsResult<Option<Vec<i32>>> {
        if let Some(key) = self.posteriors(e, g)? {
            let pp = crate::variant_context_getters::getAttributeAsDoubleArray(e, g, key, 0.)?
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            return pp
                .into_iter()
                .map(|x| round(e, x))
                .collect::<HtsResult<_>>()
                .map(Some);
        }
        readPL(e, g)
    }
    pub(super) fn hasGenotypeValuesArray(&self, e: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        Ok(invoke!(e, g, "hasPL", "()Z", &[])?.z()? || self.posteriors(e, g)?.is_some())
    }
    pub fn shouldBeReblocked(&self, e: &mut JNIEnv, v: &JObject) -> HtsResult<bool> {
        if !invoke!(e, v, "hasGenotypes", "()Z", &[])?.z()? {
            return Err(Failure(3,"java.lang.IllegalStateException: Variant contexts must contain genotypes to be reblocked.".into()));
        }
        let g = genotype(e, v)?;
        let Some(x) = self.getGenotypePosteriorsOtherwiseLikelihoods(e, &g)? else {
            return Ok(true);
        };
        let calls = finalAlleles(e, v, &g, &x)?;
        if f64::from(element(&x, 0)?) < self.options.rgqThreshold
            || !crate::gatk_variant_context_utils::genotypeHasConcreteAlt(e, &calls)?
        {
            return Ok(true);
        }
        let non = nr(e)?;
        Ok(contains(e, &calls, &non)?
            || (!invoke!(e, &g, "hasPL", "()Z", &[])?.z()?
                && !invoke!(e, &g, "hasGQ", "()Z", &[])?.z()?)
            || attrDouble(e, v, TREE_SCORE, 0.)? < self.options.treeScoreThreshold)
    }
    pub(super) fn getCalledGenotype<'j>(
        &self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let g = genotype(e, v)?;
        let Some(x) = self.getGenotypePosteriorsOtherwiseLikelihoods(e, &g)? else {
            return Err(Failure(3,format!("java.lang.IllegalStateException: Cannot verify called genotype without likelihoods or posteriors.  Error at {}:{}",text(e,v,"getContig")?,pos(e,v)?)));
        };
        let calls = finalAlleles(e, v, &g, &x)?;
        let a = alleles(e, &g)?;
        let mismatch = !invoke!(
            e,
            &calls,
            "containsAll",
            "(Ljava/util/Collection;)Z",
            &[(&a).into()]
        )?
        .z()?;
        if invoke!(e, &g, "isNoCall", "()Z", &[])?.z()? || mismatch {
            let gt = genotype(e, v)?;
            let b = genotypeBuilder(e, &gt)?;
            subset::callFromLikelihoods(e, &b, v, &gt)?;
            makeGT(e, &b)
        } else {
            genotype(e, v)
        }
    }
    fn subsetHomRefPosteriorsToRefVersusNonRef(
        &self,
        e: &mut JNIEnv,
        v: &JObject,
        b: &JObject,
    ) -> HtsResult<()> {
        let g = genotype(e, v)?;
        let best = bestAlt(e, v, &g, false)?;
        let indices = JIntArray::from(
            invoke!(
                e,
                v,
                "getGLIndicesOfAlternateAllele",
                "(Lhtsjdk/variant/variantcontext/Allele;)[I",
                &[(&best).into()]
            )?
            .l()?,
        );
        if let Some(old) = self.getGenotypePosteriorsOtherwiseLikelihoods(e, &g)? {
            let mut new = zeroPL(e, &g)?;
            for (i, k) in ints(e, &indices)?.into_iter().enumerate() {
                let value = element(&old, k as usize)?;
                element(&new, i)?;
                new[i] = value
            }
            let base = element(&new, 0)?;
            if base != 0 {
                for x in &mut new {
                    *x = x.wrapping_sub(base).max(0)
                }
            }
            setPL(e, b, &new)?;
            setGQ(e, b, secondSmallestMinusSmallest(&new))?;
        }
        Ok(())
    }
    pub fn changeCallToHomRefVersusNonRef<'j>(
        &self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
        m: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let g = genotype(e, v)?;
        let r = reference(e, v)?;
        let mut b = genotypeBuilder(e, &g)?;
        if self.options.posteriorsKey.is_none()
            && (!invoke!(e, &g, "hasPL", "()Z", &[])?.z()?
                || element(&readPL(e, &g)?.unwrap_or_default(), 0)? != 0)
        {
            let z = zeroPL(e, &g)?;
            setPL(e, &b, &z)?;
            setGQ(e, &b, 0)?;
            invoke!(
                e,
                &b,
                "noAD",
                "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[]
            )?;
            let p = ploidy(e, &g)?;
            setRef(e, &b, p, &r)?;
            invoke!(
                e,
                &b,
                "noAttributes",
                "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[]
            )?;
        } else if self.posteriors(e, &g)?.is_some() {
            self.subsetHomRefPosteriorsToRefVersusNonRef(e, v, &b)?
        } else {
            let best = bestAlt(e, v, &g, true)?;
            let p = ploidy(e, &g)?;
            let list = pair(e, &r, &best)?;
            let gs = sub::subsetAlleles(e, v, p, &list, true)?;
            let gt = invoke!(
                e,
                &gs,
                "get",
                "(I)Lhtsjdk/variant/variantcontext/Genotype;",
                &[0.into()]
            )?
            .l()?;
            b = genotypeBuilder(e, &gt)?;
            invoke!(
                e,
                &b,
                "noAttributes",
                "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[]
            )?;
            if !invoke!(e, &gt, "hasGQ", "()Z", &[])?.z()? {
                setGQ(e, &b, 0)?
            }
            if !invoke!(e, &gt, "hasPL", "()Z", &[])?.z()? {
                let z = zeroPL(e, &g)?;
                setPL(e, &b, &z)?
            }
        }
        let dp = if has(e, v, "DP")? {
            Some(depth(e, v)?)
        } else if invoke!(e, &g, "hasAD", "()Z", &[])?.z()? {
            let ad = JIntArray::from(invoke!(e, &g, "getAD", "()[I", &[])?.l()?);
            Some(ints(e, &ad)?.into_iter().fold(0, i32::wrapping_add))
        } else {
            None
        };
        if let Some(n) = dp {
            setDP(e, &b, n)?;
            let k = e.new_string(MIN_DP_FORMAT_KEY)?;
            let d = boxed(e, n)?;
            invoke!(e,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&k).into(),(&d).into()])?;
        }
        let trim = invoke!(e, &r, "length", "()I", &[])?.i()? > 1 || {
            let a = alleles(e, &g)?;
            let span = allele(e, "SPAN_DEL")?;
            contains(e, &a, &span)? || {
                let no = allele(e, "NO_CALL")?;
                contains(e, &a, &no)?
            }
        };
        let output = if trim {
            let bases =
                jni::objects::JByteArray::from(invoke!(e, &r, "getBases", "()[B", &[])?.l()?);
            let mut first = [0];
            e.get_byte_array_region(bases, 0, &mut first)?;
            e.call_static_method(
                AL,
                "create",
                "(BZ)Lhtsjdk/variant/variantcontext/Allele;",
                &[first[0].into(), true.into()],
            )?
            .l()?
        } else {
            r
        };
        let stop = end(e, v)?;
        putInt(e, m, "END", stop)?;
        let p = ploidy(e, &g)?;
        setRef(e, &b, p, &output)?;
        Ok(b)
    }
    pub fn lowQualVariantToGQ0HomRef<'j>(
        &mut self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
    ) -> HtsResult<JObject<'j>> {
        if self.options.dropLowQuals
            && (!self.isMonomorphicCallWithAlts(e, v)? || {
                let g = genotype(e, v)?;
                !invoke!(e, &g, "isCalled", "()Z", &[])?.z()?
            })
        {
            return Ok(JObject::null());
        }
        let m = map(e)?;
        let gb = self.changeCallToHomRefVersusNonRef(e, v, &m)?;
        let b = vcBuilder(e, v)?;
        let g = makeGT(e, &gb)?;
        let a = alleles(e, &g)?;
        let r = get(e, &a, 0)?;
        let non = nr(e)?;
        let l = pair(e, &r, &non)?;
        setAlleles(e, &b, &l)?;
        setGT(e, &b, &g)?;
        if let Some(last) = self.overlappingEnd(e, v)? {
            if pos(e, v)? <= last {
                let start = last.wrapping_add(1);
                if start > end(e, v)? {
                    return Ok(JObject::null());
                }
                Combiner::moveBuilderStart(
                    e,
                    &b,
                    start,
                    self.vcfWriter.gvcfBlockCombiner.referenceReader,
                )?;
            }
        }
        invoke!(
            e,
            &b,
            "unfiltered",
            "()Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[]
        )?;
        let no = e.get_static_field(VC, "NO_LOG10_PERROR", "D")?.d()?;
        invoke!(
            e,
            &b,
            "log10PError",
            "(D)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[no.into()]
        )?;
        setAttrs(e, &b, &m)?;
        Ok(b)
    }
}

impl ReblockGVCF<'_> {
    pub(super) fn isMonomorphicCallWithAlts(&self, e: &mut JNIEnv, v: &JObject) -> HtsResult<bool> {
        let g = genotype(e, v)?;
        if !self.hasGenotypeValuesArray(e, &g)? {
            return Ok(false);
        }
        let homRef = invoke!(e, &g, "isHomRef", "()Z", &[])?.z()?
            || self.isNoCalledHomRef(e, &g)?
            || (invoke!(e, &g, "hasPL", "()Z", &[])?.z()? && {
                let pls = readPL(e, &g)?.unwrap_or_default();
                pls.iter()
                    .enumerate()
                    .min_by_key(|(_, x)| **x)
                    .is_some_and(|(i, _)| i == 0)
            });
        if !homRef {
            return Ok(false);
        }
        let alt = invoke!(e, v, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        Ok(crate::gatk_variant_context_utils::genotypeHasConcreteAlt(
            e, &alt,
        )?)
    }
    fn isNoCalledHomRef(&self, e: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        if !invoke!(e, g, "isNoCall", "()Z", &[])?.z()? || !self.hasGenotypeValuesArray(e, g)? {
            return Ok(false);
        }
        let pls = self
            .getGenotypePosteriorsOtherwiseLikelihoods(e, g)?
            .unwrap_or_default();
        Ok(element(&pls, 0)? == 0)
    }
}
