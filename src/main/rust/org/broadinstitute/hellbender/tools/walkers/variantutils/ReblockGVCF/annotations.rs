//! INFO projection and raw per-allele annotations.
use super::*;
fn putText(e: &mut JNIEnv, m: &JObject, key: &str, value: &str) -> HtsResult<()> {
    let t = e.new_string(value)?;
    put(e, m, key, &t)
}
fn copy(e: &mut JNIEnv, m: &JObject, v: &JObject, key: &str) -> HtsResult<()> {
    if has(e, v, key)? {
        let k = e.new_string(key)?;
        let value = invoke!(
            e,
            v,
            "getAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[(&k).into()]
        )?
        .l()?;
        put(e, m, key, &value)?;
    }
    Ok(())
}
fn updateMQAnnotations(e: &mut JNIEnv, m: &JObject, v: &JObject) -> HtsResult<()> {
    if !has(e, v, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY)? {
        let raw = if has(e, v, RAW_RMS_MAPPING_QUALITY_DEPRECATED)? {
            attrDouble(e, v, RAW_RMS_MAPPING_QUALITY_DEPRECATED, 0.)?
        } else {
            attrDouble(e, v, "MQ", 60.)? * attrDouble(e, v, "MQ", 60.)? * f64::from(depth(e, v)?)
        };
        let mq = round(e, raw)?;
        let dp = depth(e, v)?;
        putText(
            e,
            m,
            RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
            &format!("{mq},{dp}"),
        )?;
        if has(e, v, RAW_RMS_MAPPING_QUALITY_DEPRECATED)? {
            let mq = attrDouble(e, v, RAW_RMS_MAPPING_QUALITY_DEPRECATED, 0.)?;
            let x = e
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[mq.into()],
                )?
                .l()?;
            put(e, m, RAW_RMS_MAPPING_QUALITY_DEPRECATED, &x)?;
            let dp = depth(e, v)?;
            putInt(e, m, MAPPING_QUALITY_DEPTH_DEPRECATED, dp)?;
        }
    }
    Ok(())
}
fn remap(
    e: &mut JNIEnv,
    v: &JObject,
    key: &str,
    name: &str,
    raw: bool,
    indices: &[i32],
) -> HtsResult<String> {
    let k = e.new_string(key)?;
    let s = invoke!(
        e,
        v,
        "getAttributeAsString",
        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[(&k).into(), (&JObject::null()).into()]
    )?
    .l()?;
    let mut values = Vec::new();
    if s.is_null() {
        values.resize(indices.len(), String::new())
    } else {
        let value: String = e.get_string(&JString::from(s))?.into();
        let cleaned = if value.starts_with('[') {
            value
                .chars()
                .skip(1)
                .take(value.chars().count().saturating_sub(2))
                .filter(|c| !matches!(c, ' ' | '\t' | '\r' | '\n' | '\x0b' | '\x0c'))
                .collect()
        } else {
            value
        };
        let list = array(e)?;
        for part in cleaned.split(if raw { '|' } else { ',' }) {
            let a = e.new_string(part)?;
            add(e, &list, &a)?
        }
        let filler = e.new_string("")?;
        let subset = if raw {
            sub::remapRLengthList(e, &list, indices, &filler)?
        } else {
            sub::remapALengthList(e, &list, indices, &filler)?
        };
        each(e, &subset, |e, a| {
            values.push(text(e, a, "toString")?);
            Ok(())
        })?;
        if let Some(&last) = indices.last() {
            let old = alleles(e, v)?;
            let a = get(e, &old, last)?;
            let non = nr(e)?;
            if invoke!(e, a, "equals", "(Ljava/lang/Object;)Z", &[(&non).into()])?.z()? {
                let empty = match name {
                    "AS_RMSMappingQuality" => "0.00",
                    "AS_FisherStrand" | "AS_StrandOddsRatio" => "0,0",
                    _ if name.ends_with("RankSumTest") => "",
                    _ => "0",
                };
                if let Some(x) = values.last_mut() {
                    *x = empty.into()
                }
            }
        }
    }
    Ok(if raw {
        crate::annotation_utils::encodeAnyASListWithRawDelim(&values)
    } else {
        crate::annotation_utils::encodeStringList(&values)
    })
}
impl ReblockGVCF<'_> {
    fn copyInfoAnnotations(
        &self,
        e: &mut JNIEnv,
        m: &JObject,
        v: &JObject,
        indices: &[i32],
    ) -> HtsResult<()> {
        let subset = indices.len() < invoke!(e, v, "getNAlleles", "()I", &[])?.i()? as usize;
        for (name, keys, raw) in self.annotationEngine.infoKeysForReblocking() {
            for &k in keys {
                if !REMOVE.contains(&k) {
                    copy(e, m, v, k)?
                }
            }
            if name.starts_with("AS_") {
                let reducible = !raw.is_empty();
                for &k in if reducible { raw } else { keys } {
                    if REMOVE.contains(&k) || !has(e, v, k)? {
                        continue;
                    }
                    if subset && k.starts_with("AS_") {
                        let value = remap(e, v, k, name, reducible, indices)?;
                        putText(e, m, k, &value)?;
                    } else {
                        copy(e, m, v, k)?
                    }
                }
            }
        }
        Ok(())
    }
    fn addQualAnnotations(&self, e: &mut JNIEnv, m: &JObject, v: &JObject) -> HtsResult<()> {
        let g = genotype(e, v)?;
        let pl =
            readPL(e, &g)?.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        putInt(e, m, RAW_QUAL_APPROX_KEY, element(&pl, 0)?)?;
        let gs = invoke!(
            e,
            v,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let mut dp = crate::qual_by_depth::germline::getDepth(e, &gs)?;
        if dp == 0 {
            let k = e.new_string("DP")?;
            let one = boxed(e, 1)?;
            let val = invoke!(
                e,
                m,
                "getOrDefault",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&k).into(), (&one).into()]
            )?
            .l()?;
            let string = invoke!(e, val, "toString", "()Ljava/lang/String;", &[])?.l()?;
            dp = e
                .call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&string).into()],
                )?
                .i()?;
        }
        putInt(e, m, VARIANT_DEPTH_KEY, dp)?;
        if self.annotationEngine.hasInfoAnnotation("AS_QualByDepth") {
            let mut quals = Vec::new();
            let non = nr(e)?;
            let span = allele(e, "SPAN_DEL")?;
            let a = alts(e, v)?;
            each(e, &a, |e, alt| {
                let q = if invoke!(e, alt, "equals", "(Ljava/lang/Object;)Z", &[(&non).into()])?
                    .z()?
                    || invoke!(e, alt, "equals", "(Ljava/lang/Object;)Z", &[(&span).into()])?.z()?
                {
                    0
                } else {
                    let p = ploidy(e, &g)?;
                    let r = reference(e, v)?;
                    let keep = pair(e, &r, alt)?;
                    let sub = sub::subsetAlleles(e, v, p, &keep, true)?;
                    let gt = invoke!(
                        e,
                        sub,
                        "get",
                        "(I)Lhtsjdk/variant/variantcontext/Genotype;",
                        &[0.into()]
                    )?
                    .l()?;
                    match self.getGenotypePosteriorsOtherwiseLikelihoods(e, &gt)? {
                        Some(pl) => element(&pl, 0)?,
                        None => 0,
                    }
                };
                quals.push(q.to_string());
                Ok(())
            })?;
            putText(
                e,
                m,
                AS_RAW_QUAL_APPROX_KEY,
                &format!("|{}", quals.join("|")),
            )?;
            if let Some(d) = crate::as_qual_by_depth::getAlleleDepths(e, &gs)? {
                putText(
                    e,
                    m,
                    AS_VARIANT_DEPTH_KEY,
                    &d.iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join("|"),
                )?;
            }
        }
        Ok(())
    }
    pub(super) fn composeUpdatedAnnotations(
        &self,
        e: &mut JNIEnv,
        m: &JObject,
        original: &JObject,
        indices: &[i32],
        updated: &JObject,
    ) -> HtsResult<()> {
        updateMQAnnotations(e, m, original)?;
        self.copyInfoAnnotations(e, m, original, indices)?;
        let g = genotype(e, updated)?;
        if self.options.doQualApprox {
            if self.hasGenotypeValuesArray(e, &g)? {
                self.addQualAnnotations(e, m, updated)?
            }
        } else {
            copy(e, m, original, AS_VARIANT_DEPTH_KEY)?;
            copy(e, m, original, RAW_QUAL_APPROX_KEY)?;
        }
        let list = alleles(e, &g)?;
        let mut hetero = false;
        for i in 0..size(e, &list)? {
            let a = get(e, &list, i)?;
            if invoke!(e, a, "isReference", "()Z", &[])?.z()? {
                hetero = true;
                break;
            }
        }
        let counts = array(e)?;
        for n in [0, i32::from(hetero), i32::from(!hetero)] {
            let x = boxed(e, n)?;
            add(e, &counts, &x)?
        }
        put(e, m, RAW_GENOTYPE_COUNT_KEY, &counts)?;
        for k in &self.options.annotationsToKeep {
            copy(e, m, original, k)?
        }
        Ok(())
    }
}
