//! Germline genotype merging, depth and PL reindexing from the germline branch of GATK 4.7.0.0's reference-confidence merger.
#![allow(non_snake_case)]
use crate::genotype_index_calculator::newToOldGenotypeMap;

/// generatePL(Genotype, int[]), receiving the original HTSJDK Genotype.getPL() result.
pub fn generatePL(
    old_pls: Option<&[i32]>,
    genotype_index_map_by_ploidy: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map=genotype_index_map_by_ploidy.ok_or("java.lang.NullPointerException: Cannot read the array length because \"genotypeIndexMapByPloidy\" is null")?;
    map.iter().map(|&i|{
        let values=old_pls.ok_or("java.lang.NullPointerException: Cannot load from int array because \"oldPLs\" is null")?;
        values.get(i as usize).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",values.len()))
    }).collect()
}

/// The PL branch of mergeRefConfidenceGenotypes, after its per-sample allele mapping.
pub fn remap_sample_pl(
    ploidy: i32,
    per_sample_indexes_of_relevant_alleles: Option<&[i32]>,
    old_pls: Option<&[i32]>,
) -> Result<Vec<i32>, String> {
    let map = newToOldGenotypeMap(ploidy, per_sample_indexes_of_relevant_alleles)?;
    generatePL(old_pls, Some(&map))
}

/// Select alternate-only (A) or reference-inclusive (R) FORMAT vectors.
/// Other header counts retain the original Java list, including its identity.
#[cfg(feature = "htsjdk-jni")]
pub fn generateAnnotationValueVector<'j>(
    env: &mut jni::JNIEnv<'j>,
    count: &jni::objects::JObject,
    original: &jni::objects::JObject,
    indices: &[i32],
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    use crate::allele_subsetting_utils::{remapALengthList, remapRLengthList};
    use jni::objects::JObject;
    let name = jni::objects::JString::from(env.call_method(count, "name", "()Ljava/lang/String;", &[])?.l()?);
    let kind: String = env.get_string(&name)?.into();
    match kind.as_str() {
        "A" => remapALengthList(env, original, indices, &JObject::null()),
        "R" => remapRLengthList(env, original, indices, &JObject::null()),
        _ => env.new_local_ref(original),
    }
}

#[cfg(feature = "htsjdk-jni")]
pub use germline::{calculateVCDepth, getBestDepthValue, GermlineMerger};
#[cfg(feature = "htsjdk-jni")]
mod germline {
    use crate::{
        allele_subsetting_utils::{generateAD, int_values, AlleleConstants, MappingError},
        gatk_variant_context_utils::germline::{makeGenotypeCall, AlleleList},
        genotype_gvcfs_engine::{builder, excludeFromAnnotations, make, set_alleles},
        genotype_index_calculator::in_process::newToOldGenotypeMap,
        genotype_utils::shouldBeCalled,
        instance_method::invoke,
    };
    use jni::{
        errors::Result as JniResult,
        objects::{JIntArray, JObject},
        JNIEnv,
    };

    /// The non-somatic branch used by GenotypeGVCFs and CombineGVCFs.
    pub struct GermlineMerger {
        pub callGTAlleles: bool,
    }

    fn sample_name<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        g: &JObject,
        unique: bool,
    ) -> JniResult<JObject<'j>> {
        let name = invoke!(env, g, "getSampleName", "()Ljava/lang/String;", &[])?.l()?;
        if !unique {
            return Ok(name);
        }
        let source = invoke!(env, vc, "getSource", "()Ljava/lang/String;", &[])?.l()?;
        let sb = env.new_object("java/lang/StringBuilder", "()V", &[])?;
        let dot = env.new_string(".")?;
        for value in [&name, dot.as_ref(), &source] {
            invoke!(
                env,
                &sb,
                "append",
                "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
                &[value.into()]
            )?;
        }
        invoke!(env, &sb, "toString", "()Ljava/lang/String;", &[])?.l()
    }

    fn original_alleles<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        g: &JObject,
        remapped: &JObject,
        translate: bool,
    ) -> JniResult<JObject<'j>> {
        let alleles = invoke!(env, g, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        if !translate {
            return Ok(alleles);
        }
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        let it = invoke!(env, &alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let a = env.auto_local(a);
            let index = invoke!(
                env,
                vc,
                "getAlleleIndex",
                "(Lhtsjdk/variant/variantcontext/Allele;)I",
                &[(&*a).into()]
            )?
            .i()?;
            let value = if index >= 0 {
                invoke!(
                    env,
                    remapped,
                    "get",
                    "(I)Ljava/lang/Object;",
                    &[index.into()]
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
            let value = env.auto_local(value);
            invoke!(
                env,
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&*value).into()]
            )?;
        }
        Ok(result)
    }

    // Keep a small, bounded set of immutable genotype maps for common
    // biallelic and multiallelic records. Ploidy alone is not a safe key:
    // different samples may choose different deletions at the same position.
    fn genotype_map(
        env: &mut JNIEnv,
        ploidy: i32,
        indices: &[i32],
    ) -> Result<std::rc::Rc<[i32]>, MappingError> {
        use std::{cell::RefCell, rc::Rc};
        struct Entry {
            ploidy: i32,
            alleles: Vec<i32>,
            map: Rc<[i32]>,
        }
        thread_local! { static MAPS:RefCell<Vec<Entry>>=const{RefCell::new(Vec::new())}; }
        if let Some(map) = MAPS.with(|cache| {
            cache
                .borrow()
                .iter()
                .find(|e| e.ploidy == ploidy && e.alleles == indices)
                .map(|e| Rc::clone(&e.map))
        }) {
            return Ok(map);
        }
        let map: Rc<[i32]> = newToOldGenotypeMap(env, ploidy, indices)
            .map_err(MappingError::Java)?
            .into();
        if indices.len() <= 32 && map.len() <= 4096 {
            MAPS.with(|cache| {
                let mut cache = cache.borrow_mut();
                if cache.len() == 8 {
                    cache.remove(0);
                }
                cache.push(Entry {
                    ploidy,
                    alleles: indices.to_vec(),
                    map: Rc::clone(&map),
                });
            });
        }
        Ok(map)
    }

    fn remap_pl<'j>(
        env: &mut JNIEnv<'j>,
        old: &JIntArray,
        map: &[i32],
    ) -> Result<JIntArray<'j>, MappingError> {
        // At reference-only sites, transfer just PL[0] instead of materializing
        // all original and remapped likelihoods as temporary Rust vectors.
        if map == [0] && !old.is_null() && env.get_array_length(old)? > 0 {
            let mut first = [0];
            env.get_int_array_region(old, 0, &mut first)?;
            let out = env.new_int_array(1)?;
            env.set_int_array_region(&out, 0, &first)?;
            return Ok(out);
        }
        let pls = if old.is_null() {
            None
        } else {
            Some(int_values(env, old)?)
        };
        let values = super::generatePL(pls.as_deref(), Some(map)).map_err(MappingError::Java)?;
        let out = env.new_int_array(values.len() as i32)?;
        env.set_int_array_region(&out, 0, &values)?;
        Ok(out)
    }

    fn subset(
        env: &mut JNIEnv,
        vc: &JObject,
        sample: (&JObject, bool),
        gb: &JObject,
        lists: (&JObject, &JObject),
        ploidy: i32,
        constants: &AlleleConstants,
    ) -> Result<(), MappingError> {
        let (g, fast) = sample;
        // FastGenotype's hasPL/hasAD are null checks on these same array
        // getters. Keep their local references for this sample only; read
        // the element values at the original point in the merge.
        let arrays = if fast {
            let pl = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
            let ad = JIntArray::from(invoke!(env, g, "getAD", "()[I", &[])?.l()?);
            Some((pl, ad))
        } else {
            None
        };
        let subset = if let Some((pl, ad)) = &arrays {
            !pl.is_null() || !ad.is_null()
        } else {
            invoke!(env, g, "hasPL", "()Z", &[])?.z()?
                || invoke!(env, g, "hasAD", "()Z", &[])?.z()?
        };
        if subset {
            let position = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
            let indices = constants.indices(env, lists.0, lists.1, position, g, false)?;
            let has_pl = match &arrays {
                Some((pl, _)) => !pl.is_null(),
                None => invoke!(env, g, "hasPL", "()Z", &[])?.z()?,
            };
            if has_pl {
                let map = genotype_map(env, ploidy, &indices)?;
                let fetched;
                let old = if let Some((pl, _)) = &arrays {
                    pl
                } else {
                    fetched = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
                    &fetched
                };
                let out = remap_pl(env, old, &map)?;
                invoke!(
                    env,
                    gb,
                    "PL",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&out).into()]
                )?;
            }
            let has_ad = match &arrays {
                Some((_, ad)) => !ad.is_null(),
                None => invoke!(env, g, "hasAD", "()Z", &[])?.z()?,
            };
            if has_ad {
                let fetched;
                let old = if let Some((_, ad)) = &arrays {
                    ad
                } else {
                    fetched = JIntArray::from(invoke!(env, g, "getAD", "()[I", &[])?.l()?);
                    &fetched
                };
                let values =
                    generateAD(&int_values(env, old)?, &indices).map_err(MappingError::Java)?;
                let out = env.new_int_array(values.len() as i32)?;
                env.set_int_array_region(&out, 0, &values)?;
                invoke!(
                    env,
                    gb,
                    "AD",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&out).into()]
                )?;
            }
        }
        if excludeFromAnnotations(env, g)? {
            set_alleles(env, gb, g, None)?;
        }
        Ok(())
    }

    /// Local to one traversal. Never retain a genotype, attribute value
    /// or class reference across contexts or threads.
    struct DepthReader<'j> {
        key: jni::objects::AutoLocal<'j, jni::objects::JString<'j>>,
        fast: jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
        integer: jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
        string: jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
        parse: jni::objects::JStaticMethodID,
    }
    impl<'j> DepthReader<'j> {
        fn new(env: &mut JNIEnv<'j>) -> JniResult<Self> {
            let key = env.new_string(crate::gatk_vcf_constants::MIN_DP_FORMAT_KEY)?;
            let fast = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
            let integer = env.find_class("java/lang/Integer")?;
            let string = env.find_class("java/lang/String")?;
            let parse = env.get_static_method_id(&integer, "parseInt", "(Ljava/lang/String;)I")?;
            Ok(Self {
                key: env.auto_local(key),
                fast: env.auto_local(fast),
                integer: env.auto_local(integer),
                string: env.auto_local(string),
                parse,
            })
        }

        /// MIN_DP wins even at zero. Preserve the JDK parser, including
        /// NumberFormatException and the conversion of non-string attributes.
        fn getBestDepthValue(&self, env: &mut JNIEnv, gt: &JObject) -> JniResult<i32> {
            let min: &JObject = &self.key;
            // MIN_DP is an extended key. The final FastGenotype inherits
            // getAnyAttribute's fallback to getExtendedAttribute, which
            // already tests presence. Check for an absent key only on
            // null, so that present-null is distinct from missing. Preserve
            // the original virtual call sequence for other implementations.
            let attr = if env.is_instance_of(gt, &*self.fast)? {
                let value = invoke!(
                    env,
                    gt,
                    "getExtendedAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[min.into()]
                )?
                .l()?;
                if value.is_null()
                    && !invoke!(
                        env,
                        gt,
                        "hasExtendedAttribute",
                        "(Ljava/lang/String;)Z",
                        &[min.into()]
                    )?
                    .z()?
                {
                    let depth = invoke!(env, gt, "getDP", "()I", &[])?.i()?;
                    return Ok(if depth == -1 { 0 } else { depth });
                }
                value
            } else {
                if !invoke!(
                    env,
                    gt,
                    "hasExtendedAttribute",
                    "(Ljava/lang/String;)Z",
                    &[min.into()]
                )?
                .z()?
                {
                    return if invoke!(env, gt, "hasDP", "()Z", &[])?.z()? {
                        invoke!(env, gt, "getDP", "()I", &[])?.i()
                    } else {
                        Ok(0)
                    };
                }
                invoke!(
                    env,
                    gt,
                    "getAnyAttribute",
                    "(Ljava/lang/String;)Ljava/lang/Object;",
                    &[min.into()]
                )?
                .l()?
            };
            let attr = env.auto_local(attr);
            // String.toString() returns the same final String instance.
            let converted;
            let text: &JObject = if !attr.is_null() && env.is_instance_of(&*attr, &*self.string)? {
                &attr
            } else {
                let value = invoke!(env, &*attr, "toString", "()Ljava/lang/String;", &[])?.l()?;
                converted = env.auto_local(value);
                &converted
            };
            // SAFETY: the live Integer class anchors this exact static
            // (String)int method. Both paths supply a String reference.
            unsafe {
                env.call_static_method_unchecked(
                    &*self.integer,
                    self.parse,
                    jni::signature::ReturnType::Primitive(jni::signature::Primitive::Int),
                    &[jni::objects::JValue::Object(text).as_jni()],
                )?
            }
            .i()
        }
    }
    pub fn getBestDepthValue(env: &mut JNIEnv, gt: &JObject) -> JniResult<i32> {
        DepthReader::new(env)?.getBestDepthValue(env, gt)
    }

    pub fn calculateVCDepth(env: &mut JNIEnv, vc: &JObject) -> JniResult<i32> {
        let dp = env.new_string("DP")?;
        let dp = env.auto_local(dp);
        if invoke!(
            env,
            vc,
            "hasAttribute",
            "(Ljava/lang/String;)Z",
            &[(&*dp).into()]
        )?
        .z()?
        {
            return invoke!(
                env,
                vc,
                "getAttributeAsInt",
                "(Ljava/lang/String;I)I",
                &[(&*dp).into(), 0.into()]
            )?
            .i();
        }
        let gs = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let gs = env.auto_local(gs);
        let it = invoke!(env, &*gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        let reader = DepthReader::new(env)?;
        let mut depth = 0i32;
        crate::annotation_values::for_each_genotype_iterator(env, &it, |env, gt| {
            depth = depth.wrapping_add(reader.getBestDepthValue(env, gt)?);
            Ok(true)
        })?;
        Ok(depth)
    }

    impl GermlineMerger {
        pub fn mergeRefConfidenceGenotypes<'j>(
            &self,
            env: &mut JNIEnv<'j>,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            samplesAreUniquified: bool,
            useRemappedAllelesForGenotyping: bool,
        ) -> Result<JObject<'j>, MappingError> {
            let result = env
                .call_static_method(
                    "htsjdk/variant/variantcontext/GenotypesContext",
                    "create",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[],
                )?
                .l()?;
            self.append_genotypes(
                env,
                vc,
                remapped,
                targets,
                &result,
                (samplesAreUniquified, useRemappedAllelesForGenotyping),
            )?;
            Ok(result)
        }

        /// Adjacent genotype and depth steps of the non-somatic merge loop.
        /// The output must be merge's private, fresh GenotypesContext. Discard
        /// it on any error. Appending directly avoids an intermediate context
        /// and addAll, while still calculating depth from the input VC only
        /// after all genotypes of this VC were successfully merged.
        pub fn mergeGenotypesAndDepth(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            output: &JObject,
            flags: (bool, bool),
        ) -> Result<i32, MappingError> {
            self.append_genotypes(env, vc, remapped, targets, output, flags)?;
            Ok(calculateVCDepth(env, vc)?)
        }

        fn append_genotypes(
            &self,
            env: &mut JNIEnv,
            vc: &JObject,
            remapped: &JObject,
            targets: &JObject,
            result: &JObject,
            flags: (bool, bool),
        ) -> Result<(), MappingError> {
            let (samplesAreUniquified, useRemappedAllelesForGenotyping) = flags;
            // getMaxPloidy populates the HTSJDK context's lazy cache.
            invoke!(env, vc, "getMaxPloidy", "(I)I", &[2.into()])?;
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let it = invoke!(env, &gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            // Resolve constructors once for this live class and merge. Each
            // sample still owns a fresh builder, genotype and output arrays.
            let constants = AlleleConstants::new(env)?;
            let linked = AlleleList::new(env)?;
            let fast_class = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
            let builder_class = env.find_class("htsjdk/variant/variantcontext/GenotypeBuilder")?;
            let copy = env.get_method_id(
                &builder_class,
                "<init>",
                "(Lhtsjdk/variant/variantcontext/Genotype;)V",
            )?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(128, |env| -> Result<(), MappingError> {
                    let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    let fast = env.is_instance_of(&g, &fast_class)?;
                    let name = if samplesAreUniquified || !fast {
                        Some(sample_name(env, vc, &g, samplesAreUniquified)?)
                    } else {
                        None
                    };
                    let ploidy = invoke!(env, &g, "getPloidy", "()I", &[])?.i()?;
                    // SAFETY: copy is the Genotype copy constructor on the
                    // anchored builder class. The context contains Genotypes.
                    let gb = unsafe {
                        env.new_object_unchecked(
                            &builder_class,
                            copy,
                            &[jni::objects::JValue::Object(&g).as_jni()],
                        )?
                    };
                    subset(
                        env,
                        vc,
                        (&g, fast),
                        &gb,
                        (remapped, targets),
                        ploidy,
                        &constants,
                    )?;
                    // The constructor already copied an unmodified FastGenotype name.
                    if let Some(name) = name {
                        invoke!(
                            env,
                            &gb,
                            "name",
                            "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&name).into()]
                        )?;
                    }
                    if fast && !useRemappedAllelesForGenotyping {
                        // With unchanged alleles the temporary copy would provide
                        // exactly these same values. Neither assignment mode uses
                        // the transient PL-to-GL vector produced by FastGenotype.
                        let best_match = self.callGTAlleles && shouldBeCalled(env, &g)?;
                        makeGenotypeCall(env, ploidy, &gb, best_match, targets, &g, &linked)?;
                    } else {
                        let alleles = original_alleles(
                            env,
                            vc,
                            &g,
                            remapped,
                            useRemappedAllelesForGenotyping,
                        )?;
                        let best_match = self.callGTAlleles && shouldBeCalled(env, &g)?;
                        // Preserve argument evaluation, including any HTSJDK PL
                        // decoding failure, even though neither assignment uses GLs.
                        if invoke!(env, &g, "hasLikelihoods", "()Z", &[])?.z()? {
                            let gl = invoke!(
                                env,
                                &g,
                                "getLikelihoods",
                                "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                                &[]
                            )?
                            .l()?;
                            invoke!(env, gl, "getAsVector", "()[D", &[])?;
                        }
                        let original = builder(env, &g)?;
                        invoke!(
                            env,
                            &original,
                            "alleles",
                            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                            &[(&alleles).into()]
                        )?;
                        let original = make(env, &original)?;
                        makeGenotypeCall(
                            env, ploidy, &gb, best_match, targets, &original, &linked,
                        )?;
                    }
                    let merged = make(env, &gb)?;
                    invoke!(
                        env,
                        result,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&merged).into()]
                    )?;
                    Ok(())
                })?;
            }
            Ok(())
        }
    }
}
