//! Shared state and operations of GATK 4.7.0.0 GVCFBlock.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

pub(crate) const MAX_GENOTYPE_QUAL: i32 = 99;
pub(crate) fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
pub(crate) fn boxed<'j>(env: &mut JNIEnv<'j>, n: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[n.into()],
        )?
        .l()?)
}
pub(crate) fn genotype<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        vc,
        "getGenotype",
        "(I)Lhtsjdk/variant/variantcontext/Genotype;",
        &[0.into()]
    )?
    .l()?)
}
pub(crate) fn end<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<i32> {
    let key = env.new_string("END")?;
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    Ok(invoke!(
        env,
        vc,
        "getAttributeAsInt",
        "(Ljava/lang/String;I)I",
        &[(&key).into(), start.into()]
    )?
    .i()?)
}

pub struct GVCFBlock {
    startingVC: GlobalRef,
    minGQ: i32,
    maxGQ: i32,
    reference: GlobalRef,
    pub(crate) DPs: Vec<i32>,
    pub(crate) end: i32,
}

impl GVCFBlock {
    pub fn new(
        env: &mut JNIEnv,
        startingVC: &JObject,
        lowerGQBound: i32,
        upperGQBound: i32,
    ) -> HtsResult<Self> {
        if startingVC.is_null() {
            return Err(invalid("startingVC cannot be null"));
        }
        let reference = invoke!(
            env,
            startingVC,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let mut result = Self {
            startingVC: env.new_global_ref(startingVC)?,
            minGQ: lowerGQBound,
            maxGQ: upperGQBound,
            reference: env.new_global_ref(reference)?,
            DPs: Vec::new(),
            end: end(env, startingVC)?,
        };
        let g = genotype(env, startingVC)?;
        result.record_depth(env, &g)?;
        Ok(result)
    }
    pub(crate) fn record_depth(&mut self, env: &mut JNIEnv, g: &JObject) -> HtsResult<()> {
        if g.is_null() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.Genotype.hasDP()\" because \"g\" is null".into()));
        }
        if invoke!(env, g, "hasDP", "()Z", &[])?.z()? {
            self.DPs
                .push(invoke!(env, g, "getDP", "()I", &[])?.i()?.max(0));
        }
        Ok(())
    }

    // Construct the builder before invoking the concrete block's genotype factory.
    pub fn toVariantContext<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        createHomRefGenotype: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<JObject<'j>> {
        let b = env.new_object(
            "htsjdk/variant/variantcontext/VariantContextBuilder",
            "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
            &[self.getStartingVC().into()],
        )?;
        let attrs = env.new_object("java/util/LinkedHashMap", "(I)V", &[2.into()])?;
        invoke!(
            env,
            &b,
            "attributes",
            "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&attrs).into()]
        )?;
        invoke!(
            env,
            &b,
            "stop",
            "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[i64::from(self.end).into()]
        )?;
        let key = env.new_string("END")?;
        let value = boxed(env, self.end)?;
        invoke!(env,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&key).into(),(&value).into()])?;
        let g = createHomRefGenotype(env)?;
        let gs = env.new_object_array(1, "htsjdk/variant/variantcontext/Genotype", &g)?;
        invoke!(env,&b,"genotypes","([Lhtsjdk/variant/variantcontext/Genotype;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&gs).into()])?;
        Ok(invoke!(
            env,
            &b,
            "make",
            "()Lhtsjdk/variant/variantcontext/VariantContext;",
            &[]
        )?
        .l()?)
    }
    pub fn withinBounds(&self, gq: i32) -> bool {
        self.minGQ <= gq && gq < self.maxGQ
    }
    pub fn getMinDP(&self) -> HtsResult<i32> {
        self.DPs
            .iter()
            .min()
            .copied()
            .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))
    }
    pub fn getMedianDP(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        if self.DPs.is_empty() {
            return Err(invalid(
                "The collection is empty: cannot take the median of a collection with no values.",
            ));
        }
        // Only the conversion buffer is temporary. Preserve the Java double[]
        // and Commons Math Median evaluation even for one-element blocks.
        let len = self.DPs.len();
        let mut inline = [0.0; 16];
        let mut overflow;
        let values = if len <= inline.len() {
            &mut inline[..len]
        } else {
            overflow = vec![0.0; len];
            overflow.as_mut_slice()
        };
        crate::math_utils::median_values(&self.DPs, values);
        let data = env.new_double_array(len as i32)?;
        env.set_double_array_region(&data, 0, values)?;
        let median = env.new_object(
            "org/apache/commons/math3/stat/descriptive/rank/Median",
            "()V",
            &[],
        )?;
        let value = invoke!(env, median, "evaluate", "([D)D", &[(&data).into()])?.d()?;
        Ok(env
            .call_static_method("java/lang/Math", "round", "(D)J", &[value.into()])?
            .j()? as i32)
    }
    pub fn getGQUpperBound(&self) -> i32 {
        self.maxGQ
    }
    pub fn getGQLowerBound(&self) -> i32 {
        self.minGQ
    }
    pub fn isContiguous(&self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
        let contig = self.getContig(env)?;
        let start = self.getStart(env)?;
        let location = env.new_object(
            "htsjdk/samtools/util/Interval",
            "(Ljava/lang/String;II)V",
            &[(&contig).into(), start.into(), self.end.into()],
        )?;
        Ok(invoke!(
            env,
            vc,
            "withinDistanceOf",
            "(Lhtsjdk/samtools/util/Locatable;I)Z",
            &[(&location).into(), 1.into()]
        )?
        .z()?)
    }
    pub fn getStartingVC(&self) -> &JObject<'static> {
        self.startingVC.as_obj()
    }
    pub fn getContig<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Ok(invoke!(
            env,
            self.getStartingVC(),
            "getContig",
            "()Ljava/lang/String;",
            &[]
        )?
        .l()?)
    }
    pub fn getStart(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        Ok(invoke!(env, self.getStartingVC(), "getStart", "()I", &[])?.i()?)
    }
    pub fn getEnd(&self) -> i32 {
        self.end
    }
    pub fn getRef(&self) -> &JObject<'static> {
        self.reference.as_obj()
    }
    pub fn getSize(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        Ok(self.end.wrapping_sub(self.getStart(env)?).wrapping_add(1))
    }
    pub fn toString(&self) -> String {
        format!("HomRefBlock{{minGQ={}, maxGQ={}}}", self.minGQ, self.maxGQ)
    }
}
