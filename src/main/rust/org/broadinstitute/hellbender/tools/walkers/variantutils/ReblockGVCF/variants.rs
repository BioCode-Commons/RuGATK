//! Trimming, genotype/AD cleanup, and filling reference gaps left by deletions.
use super::*;
fn index(e: &mut JNIEnv, l: &JObject, a: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, l, "indexOf", "(Ljava/lang/Object;)I", &[a.into()])?.i()?)
}
fn length(e: &mut JNIEnv, a: &JObject) -> HtsResult<i32> {
    Ok(invoke!(e, a, "length", "()I", &[])?.i()?)
}
impl ReblockGVCF<'_> {
    fn getAllelesToDrop<'j>(
        &self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
        g: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let drop = array(e)?;
        let alt = alts(e, v)?;
        each(e, &alt, |e, a| {
            if !invoke!(e, a, "isSymbolic", "()Z", &[])?.z()? {
                let called = alleles(e, g)?;
                if !contains(e, &called, a)? {
                    add(e, &drop, a)?
                }
            }
            Ok(())
        })?;
        let called = alleles(e, g)?;
        let span = allele(e, "SPAN_DEL")?;
        if contains(e, &called, &span)?
            && (self.vcfWriter.siteOverlapsBuffer(e, v)?
                || match self.vcfWriter.getVcfOutputEnd()? {
                    None => true,
                    Some(x) => x.getEnd() < pos(e, v)?,
                })
        {
            add(e, &drop, &span)?
        }
        Ok(drop)
    }
    fn removeNonRefADs<'j>(e: &mut JNIEnv<'j>, g: &JObject, i: i32) -> HtsResult<JObject<'j>> {
        if invoke!(e, g, "hasAD", "()Z", &[])?.z()? && i != -1 {
            let ad = JIntArray::from(invoke!(e, g, "getAD", "()[I", &[])?.l()?);
            if e.get_array_length(&ad)? >= i {
                let mut count = [0];
                e.get_int_array_region(&ad, i, &mut count)?;
                if count[0] > 0 {
                    let b = genotypeBuilder(e, g)?;
                    e.set_int_array_region(&ad, i, &[0])?;
                    invoke!(
                        e,
                        &b,
                        "AD",
                        "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                        &[(&ad).into()]
                    )?;
                    let dp = if invoke!(e, g, "hasDP", "()Z", &[])?.z()? {
                        invoke!(e, g, "getDP", "()I", &[])?
                            .i()?
                            .wrapping_sub(count[0])
                    } else {
                        ints(e, &ad)?.into_iter().fold(0, i32::wrapping_add)
                    };
                    setDP(e, &b, dp)?;
                    return makeGT(e, &b);
                }
            }
        }
        Ok(e.new_local_ref(g)?)
    }
    pub fn cleanUpHighQualityVariant<'j>(
        &mut self,
        e: &mut JNIEnv<'j>,
        v: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let m = map(e)?;
        let g = self.getCalledGenotype(e, v)?;
        let mut b = vcBuilder(e, v)?;
        setAttrs(e, &b, &m)?;
        setGT(e, &b, &g)?;
        let drop = self.getAllelesToDrop(e, v, &g)?;
        let n = invoke!(e, v, "getNAlleles", "()I", &[])?.i()?;
        let mut indices = vec![0; n as usize];
        let old = alleles(e, v)?;
        let new = e.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[(&old).into()],
        )?;
        if size(e, &drop)? > 0 && !self.options.keepAllAlts {
            invoke!(
                e,
                &new,
                "removeAll",
                "(Ljava/util/Collection;)Z",
                &[(&drop).into()]
            )?;
            let orig = invoke!(
                e,
                v,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let p = ploidy(e, &g)?;
            let gs = subset::subsetAllelesWithAnnotations::<true>(
                e,
                &orig,
                p,
                &old,
                &new,
                subset::GenotypeAssignmentMethod::UsePLsToAssign,
                &self.alleleBasedLengthAnnots,
            )?;
            let gt = invoke!(
                e,
                &gs,
                "get",
                "(I)Lhtsjdk/variant/variantcontext/Genotype;",
                &[0.into()]
            )?
            .l()?;
            if invoke!(e, &gt, "isHomRef", "()Z", &[])?.z()?
                || !invoke!(e, &gt, "hasGQ", "()Z", &[])?.z()?
                || {
                    let list = alleles(e, &gt)?;
                    let no = allele(e, "NO_CALL")?;
                    contains(e, &list, &no)?
                }
            {
                if self.options.dropLowQuals {
                    return Ok(JObject::null());
                }
                self.addLow(e, v)?;
                return Ok(JObject::null());
            }
            invoke!(e,&b,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&gs).into()])?;
            setAlleles(e, &b, &new)?;
            let untrim = make(e, &b)?;
            let trimmed = crate::gatk_variant_context_utils::trimAlleles(e, &untrim, false, true)?;
            b = vcBuilder(e, &trimmed)?;
            indices.clear();
            each(e, &new, |e, a| {
                indices.push(index(e, &old, a)?);
                Ok(())
            })?;
            let dp = if has(e, v, "DP")? {
                depth(e, v)?
            } else if invoke!(e, &g, "hasDP", "()Z", &[])?.z()? {
                invoke!(e, &g, "getDP", "()I", &[])?.i()?
            } else {
                0
            };
            self.addRefBlockIfNecessary(e, v, &drop, &trimmed, dp)?;
        }
        let updated = make(e, &b)?;
        let gt = genotype(e, &updated)?;
        let non = nr(e)?;
        let i = invoke!(
            e,
            &updated,
            "getAlleleIndex",
            "(Lhtsjdk/variant/variantcontext/Allele;)I",
            &[(&non).into()]
        )?
        .i()?;
        let clean = Self::removeNonRefADs(e, &gt, i)?;
        if self.options.addFiltersToFormatField {
            let filters = invoke!(e, &updated, "getFilters", "()Ljava/util/Set;", &[])?.l()?;
            let l = e.new_object(
                "java/util/ArrayList",
                "(Ljava/util/Collection;)V",
                &[(&filters).into()],
            )?;
            let gb = genotypeBuilder(e, &clean)?;
            invoke!(
                e,
                &gb,
                "filters",
                "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[(&l).into()]
            )?;
            let gt = makeGT(e, &gb)?;
            setGT(e, &b, &gt)?;
        } else {
            setGT(e, &b, &clean)?
        }
        self.composeUpdatedAnnotations(e, &m, v, &indices, &updated)?;
        setAttrs(e, &b, &m)?;
        if !self.options.keepFilters {
            invoke!(
                e,
                &b,
                "unfiltered",
                "()Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[]
            )?;
        }
        make(e, &b)
    }
    fn addRefBlockIfNecessary(
        &mut self,
        e: &mut JNIEnv,
        v: &JObject,
        drop: &JObject,
        trimmed: &JObject,
        dp: i32,
    ) -> HtsResult<()> {
        let r = reference(e, v)?;
        let old = length(e, &r)?;
        let r2 = reference(e, trimmed)?;
        let new = length(e, &r2)?;
        let g = genotype(e, v)?;
        let last = self.vcfWriter.getVcfOutputEnd()?.map_or(-1, |p| p.getEnd());
        if new >= old {
            return Ok(());
        }
        let Some(pl) = self.getGenotypePosteriorsOtherwiseLikelihoods(e, &g)? else {
            return Ok(());
        };
        let span = allele(e, "SPAN_DEL")?;
        let mut shortest = None;
        for i in 0..size(e, drop)? {
            let a = get(e, drop, i)?;
            if invoke!(e, &a, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?.z()? {
                continue;
            }
            let n = text(e, &a, "getBaseString")?.encode_utf16().count();
            if shortest.as_ref().is_none_or(|(len, _)| n < *len) {
                shortest = Some((n, a))
            }
        }
        let Some((_, alt)) = shortest else {
            return Err(crate::gatk_exception::GATKException::new(format!(
                "No shortest ALT at {} across alleles: {}",
                pos(e, v)?,
                text(e, drop, "toString")?
            ))
            .into_failure());
        };
        let p = ploidy(e, &g)?;
        let a = alleles(e, v)?;
        let n = size(e, &a)?;
        let keep = [index(e, &a, &r)? as u32, index(e, &a, &alt)? as u32];
        let mut x = subset::subsettedPLIndices(e, p, n, &keep)?
            .into_iter()
            .map(|i| element(&pl, i))
            .collect::<HtsResult<Vec<_>>>()?;
        let min = x.iter().min().copied().unwrap_or(0);
        for n in &mut x {
            *n = n.wrapping_sub(min)
        }
        // The original loop updates element zero before subtracting it at later indices.
        if element(&x, 0)? != 0 {
            for i in 0..x.len() {
                x[i] = x[i].wrapping_sub(x[0]).max(0)
            }
        }
        let gb = e.new_object(GB, "()V", &[])?;
        let stop = end(e, v)?;
        let start = stop.wrapping_sub(old - new).max(last).wrapping_add(1);
        let chr = invoke!(e, v, "getContig", "()Ljava/lang/String;", &[])?.l()?;
        let bases = crate::reference_utils::getRefBaseAtPosition(
            e,
            self.vcfWriter.gvcfBlockCombiner.referenceReader,
            &chr,
            start,
        )?;
        let a = e
            .call_static_method(
                AL,
                "create",
                "([BZ)Lhtsjdk/variant/variantcontext/Allele;",
                &[(&bases).into(), true.into()],
            )?
            .l()?;
        setPL(e, &gb, &x)?;
        setGQ(e, &gb, secondSmallestMinusSmallest(&x))?;
        setRef(e, &gb, 2, &a)?;
        setDP(e, &gb, dp)?;
        if start > last && stop > last {
            let b = e.new_object(VCB, "()V", &[])?;
            invoke!(
                e,
                &b,
                "chr",
                "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&chr).into()]
            )?;
            invoke!(
                e,
                &b,
                "start",
                "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[i64::from(start).into()]
            )?;
            invoke!(
                e,
                &b,
                "stop",
                "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[i64::from(stop).into()]
            )?;
            let non = nr(e)?;
            let l = pair(e, &a, &non)?;
            setAlleles(e, &b, &l)?;
            let k = e.new_string("END")?;
            let val = boxed(e, stop)?;
            invoke!(e,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&k).into(),(&val).into()])?;
            let gt = makeGT(e, &gb)?;
            setGT(e, &b, &gt)?;
            let block = make(e, &b)?;
            self.vcfWriter.add(e, &block)?;
        }
        Ok(())
    }
}

impl ReblockGVCF<'_> {
    pub(super) fn subsetAnnotationsIfNecessary<'j>(
        &self,
        e: &mut JNIEnv<'j>,
        original: &JObject,
        regenotyped: &JObject,
    ) -> HtsResult<JObject<'j>> {
        if invoke!(e, regenotyped, "getNAlleles", "()I", &[])?.i()?
            == invoke!(e, original, "getNAlleles", "()I", &[])?.i()?
        {
            return Ok(invoke!(e, original, "getAttributes", "()Ljava/util/Map;", &[])?.l()?);
        }
        let old = alleles(e, original)?;
        let new = alleles(e, regenotyped)?;
        let mut indices = Vec::new();
        each(e, &new, |e, a| {
            indices.push(index(e, &old, a)?);
            Ok(())
        })?;
        let m = map(e)?;
        self.composeUpdatedAnnotations(e, &m, original, &indices, regenotyped)?;
        Ok(m)
    }
}
