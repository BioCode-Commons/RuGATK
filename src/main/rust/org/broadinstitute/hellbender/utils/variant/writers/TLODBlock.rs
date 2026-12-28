//! Tumor log-odds bounds and depth summary for a somatic reference block.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::{MIN_DP_FORMAT_KEY, TUMOR_LOG_10_ODDS_KEY},
    gvcf_block::{boxed, genotype, invalid, GVCFBlock},
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

pub struct TLODBlock {
    block: GVCFBlock,
    minBlockLOD: f64,
    partitionPrecision: i32,
}
impl std::ops::Deref for TLODBlock {
    type Target = GVCFBlock;
    fn deref(&self) -> &Self::Target {
        &self.block
    }
}

pub(crate) fn scale(env: &mut JNIEnv, precision: i32) -> HtsResult<f64> {
    Ok(env
        .call_static_method(
            "java/lang/Math",
            "pow",
            "(DD)D",
            &[10.0.into(), f64::from(precision).into()],
        )?
        .d()?)
}

pub(crate) fn lod(env: &mut JNIEnv, g: &JObject) -> HtsResult<f64> {
    let key = env.new_string(TUMOR_LOG_10_ODDS_KEY)?;
    let value = invoke!(
        env,
        g,
        "getExtendedAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[(&key).into()]
    )?
    .l()?;
    if value.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" is null".into()));
    }
    // The somatic reference model writes a boxed Double. For finite doubles
    // the Java decimal round trip preserves all bits, including signed zero.
    // Always fetch the current attribute; no value survives this call.
    if env.is_instance_of(&value, "java/lang/Double")? {
        let number = invoke!(env, &value, "doubleValue", "()D", &[])?.d()?;
        if number.is_finite() {
            return Ok(number);
        }
    }
    let s = invoke!(env, value, "toString", "()Ljava/lang/String;", &[])?.l()?;
    Ok(env
        .call_static_method(
            "java/lang/Double",
            "parseDouble",
            "(Ljava/lang/String;)D",
            &[(&s).into()],
        )?
        .d()?)
}
pub(crate) fn boxedDouble<'j>(env: &mut JNIEnv<'j>, d: f64) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[d.into()],
        )?
        .l()?)
}
fn decimal(env: &mut JNIEnv, x: f64) -> HtsResult<String> {
    let s = JString::from(
        env.call_static_method(
            "java/lang/Double",
            "toString",
            "(D)Ljava/lang/String;",
            &[x.into()],
        )?
        .l()?,
    );
    let value = env.get_string(&s)?.into();
    Ok(value)
}

impl TLODBlock {
    pub fn new(
        env: &mut JNIEnv,
        vc: &JObject,
        lower: i32,
        upper: i32,
        partitionPrecision: i32,
    ) -> HtsResult<Self> {
        let mut result = Self {
            block: GVCFBlock::new(env, vc, lower, upper)?,
            minBlockLOD: f64::INFINITY,
            partitionPrecision,
        };
        let g = genotype(env, vc)?;
        let key = env.new_string(TUMOR_LOG_10_ODDS_KEY)?;
        if invoke!(
            env,
            &g,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&key).into()]
        )?
        .z()?
        {
            result.setMinBlockLod(env, &g)?;
        }
        Ok(result)
    }
    fn convertLODtoInt(&self, env: &mut JNIEnv, d: f64) -> HtsResult<i32> {
        Ok((d * scale(env, self.partitionPrecision)?).floor() as i32)
    }
    fn convertIntToLOD(&self, env: &mut JNIEnv, value: i32) -> HtsResult<f64> {
        Ok(f64::from(value) / scale(env, self.partitionPrecision)?)
    }
    pub fn getMinBlockLOD(&self) -> f64 {
        self.minBlockLOD
    }
    pub fn getLODLowerBound(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        self.convertIntToLOD(env, self.getGQLowerBound())
    }
    pub fn getLODUpperBound(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        self.convertIntToLOD(env, self.getGQUpperBound())
    }
    pub fn withinBoundsLOD(&self, env: &mut JNIEnv, d: f64) -> HtsResult<bool> {
        Ok(self.block.withinBounds(self.convertLODtoInt(env, d)?))
    }
    pub fn createHomRefGenotype<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &JObject,
        _floor: bool,
    ) -> HtsResult<JObject<'j>> {
        let copies = env
            .call_static_method(
                "java/util/Collections",
                "nCopies",
                "(ILjava/lang/Object;)Ljava/util/List;",
                &[2.into(), self.getRef().into()],
            )?
            .l()?;
        let b = env.new_object(
            "htsjdk/variant/variantcontext/GenotypeBuilder",
            "(Ljava/lang/String;Ljava/util/List;)V",
            &[name.into(), (&copies).into()],
        )?;
        for method in ["noAD", "noPL", "noAttributes"] {
            env.call_method(
                &b,
                method,
                "()Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[],
            )?;
        }
        let key = env.new_string(TUMOR_LOG_10_ODDS_KEY)?;
        let min = boxedDouble(env, self.minBlockLOD)?;
        invoke!(
            env,
            &b,
            "attribute",
            "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&key).into(), (&min).into()]
        )?;
        if !self.DPs.is_empty() {
            let dp = self.getMedianDP(env)?;
            invoke!(
                env,
                &b,
                "DP",
                "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                &[dp.into()]
            )?;
            let key = env.new_string(MIN_DP_FORMAT_KEY)?;
            let min = boxed(env, self.getMinDP()?)?;
            invoke!(env,&b,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&key).into(),(&min).into()])?;
        }
        Ok(invoke!(
            env,
            &b,
            "make",
            "()Lhtsjdk/variant/variantcontext/Genotype;",
            &[]
        )?
        .l()?)
    }
    pub fn toVariantContext<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        name: &JObject,
        floor: bool,
    ) -> HtsResult<JObject<'j>> {
        self.block
            .toVariantContext(env, |env| self.createHomRefGenotype(env, name, floor))
    }
    pub fn add_at(&mut self, env: &mut JNIEnv, pos: i32, g: &JObject) -> HtsResult<()> {
        self.add(env, pos, pos, g)
    }
    pub fn add(&mut self, env: &mut JNIEnv, pos: i32, newEnd: i32, g: &JObject) -> HtsResult<()> {
        if g.is_null() {
            return Err(invalid("genotype cannot be null"));
        }
        if pos != self.end.wrapping_add(1) {
            return Err(invalid(format!(
                "adding genotype at pos {pos} isn't contiguous with previous end {}",
                self.end
            )));
        }
        self.setMinBlockLod(env, g)?;
        self.block.end = newEnd;
        self.block.record_depth(env, g)
    }
    fn setMinBlockLod(&mut self, env: &mut JNIEnv, g: &JObject) -> HtsResult<()> {
        let current = lod(env, g)?;
        if !self.withinBoundsLOD(env, current)? {
            let lower = self.getLODLowerBound(env)?;
            let upper = self.getLODUpperBound(env)?;
            return Err(invalid(format!(
                "cannot add a genotype with LOD={} because it's not within bounds [{},{})",
                decimal(env, current)?,
                decimal(env, lower)?,
                decimal(env, upper)?
            )));
        }
        if self.minBlockLOD == f64::INFINITY || current < self.minBlockLOD {
            self.minBlockLOD = current;
        }
        Ok(())
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        let lower = self.getLODLowerBound(env)?;
        let upper = self.getLODUpperBound(env)?;
        Ok(format!(
            "TLODBlock{{minLOD={}, maxLOD={}}}",
            decimal(env, lower)?,
            decimal(env, upper)?
        ))
    }
}
