//! TLOD partitions and merge decisions in Mutect2 reference-confidence mode.
#![allow(non_snake_case)]
use crate::{
    gvcf_block::{boxed, invalid},
    gvcf_block_combiner::{endpoints, put, BlockCombiner, ReferenceBlock, MAP},
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
    tlod_block::{boxedDouble, lod, scale, TLODBlock},
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

pub type SomaticGVCFBlockCombiner = BlockCombiner<TLODBlock>;

fn format(env: &mut JNIEnv, pattern: &str, args: &[f64]) -> HtsResult<String> {
    let fmt = env.new_string(pattern)?;
    let values = env.new_object_array(args.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, &x) in args.iter().enumerate() {
        let d = boxedDouble(env, x)?;
        env.set_object_array_element(&values, i as i32, d)?;
    }
    let value = JString::from(
        env.call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&values).into()],
        )?
        .l()?,
    );
    let message = env.get_string(&value)?.into();
    Ok(message)
}
impl SomaticGVCFBlockCombiner {
    pub fn new(env: &mut JNIEnv, partitions: &JObject, _defaultPloidy: i32) -> HtsResult<Self> {
        let (map, precision) = Self::parsePartitions(env, partitions)?;
        Self::withPartitions(env, &map, false, precision)
    }
    pub fn withPrecision(
        env: &mut JNIEnv,
        partitions: &JObject,
        defaultPloidy: i32,
        precision: i32,
    ) -> HtsResult<Self> {
        // The superclass dispatches parsePartitions before the explicit override.
        let mut result = Self::new(env, partitions, defaultPloidy)?;
        result.settings = precision;
        Ok(result)
    }
    pub fn partitionPrecision(&self) -> i32 {
        self.settings
    }
    pub fn convertLODtoInt(env: &mut JNIEnv, d: f64, precision: i32) -> HtsResult<i32> {
        Ok((d * scale(env, precision)?).floor() as i32)
    }
    pub fn genotypeCanBeMergedInCurrentBlock(
        &self,
        env: &mut JNIEnv,
        g: &JObject,
    ) -> HtsResult<bool> {
        let value = lod(env, g)?;
        let Some(current) = self.currentBlock.as_ref() else {
            return Ok(false);
        };
        Ok(current.withinBounds(Self::convertLODtoInt(env, value, self.settings)?))
    }
    pub fn createNewBlock(
        &self,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<TLODBlock> {
        let value = lod(env, g)?;
        let n = Self::convertLODtoInt(env, value, self.settings)?;
        let key = boxed(env, n)?;
        let range = invoke!(
            env,
            self.gqPartitions.as_obj(),
            "get",
            "(Ljava/lang/Comparable;)Ljava/lang/Object;",
            &[(&key).into()]
        )?
        .l()?;
        if range.is_null() {
            let gt = text(env, g, "toString")?;
            let record = text(env, vc, "toString")?;
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: LOD for genotype {gt} from {record} didn't fit into any partition")));
        }
        let (lower, upper) = endpoints(env, &range)?;
        TLODBlock::new(env, vc, lower, upper, self.settings)
    }
    pub fn parsePartitions<'j>(
        env: &mut JNIEnv<'j>,
        partitions: &JObject,
    ) -> HtsResult<(JObject<'j>, i32)> {
        let precision = Self::calculatePartitionPrecision(env, partitions)?;
        if invoke!(env, partitions, "isEmpty", "()Z", &[])?.z()? {
            return Err(invalid(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        let it = invoke!(env, partitions, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let n = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if n.is_null() {
                return Err(invalid(
                    "The list of TLOD partitions contains a null integer",
                ));
            }
            env.delete_local_ref(n)?;
        }
        let map=env.call_static_method(MAP,"create","()Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/TreeRangeMap;",&[])?.l()?;
        let mut last = i32::MIN;
        let it = invoke!(env, partitions, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let n = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let n = env.auto_local(n);
            let value = invoke!(env, &*n, "doubleValue", "()D", &[])?.d()?;
            let threshold = Self::convertLODtoInt(env, value, precision)?;
            put(env, &map, last, threshold)?;
            last = threshold;
        }
        put(env, &map, last, i32::MAX)?;
        Ok((map, precision))
    }
    fn calculatePartitionPrecision(env: &mut JNIEnv, partitions: &JObject) -> HtsResult<i32> {
        if partitions.is_null() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.util.List.iterator()\" because \"gqPartitions\" is null".into()));
        }
        let mut smallest = f64::INFINITY;
        let mut last = f64::NEG_INFINITY;
        let it = invoke!(env, partitions, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let n = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if n.is_null() {
                return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.lang.Number.doubleValue()\" because \"num\" is null".into()));
            }
            let n = env.auto_local(n);
            let value = invoke!(env, &*n, "doubleValue", "()D", &[])?.d()?;
            if value == last {
                return Err(invalid(format(
                    env,
                    "The value %f appears more than once in the list of TLOD partitions.",
                    &[value],
                )?));
            }
            if value.is_nan() || value < last {
                return Err(invalid(format(env,"The list of TLOD partitions is out of order. Previous value is %f but the next is %f.",&[last,value])?));
            }
            let delta = value - last;
            if delta < smallest {
                smallest = delta;
            }
            last = value;
        }
        let log = env
            .call_static_method("java/lang/Math", "log10", "(D)D", &[smallest.into()])?
            .d()?;
        Ok((-log).ceil() as i32)
    }
}

impl ReferenceBlock for TLODBlock {
    type Settings = i32;
    fn can_merge(c: &BlockCombiner<Self>, env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
        c.genotypeCanBeMergedInCurrentBlock(env, g)
    }
    fn new_block(
        c: &BlockCombiner<Self>,
        env: &mut JNIEnv,
        vc: &JObject,
        g: &JObject,
    ) -> HtsResult<Self> {
        c.createNewBlock(env, vc, g)
    }
    fn extend(&mut self, env: &mut JNIEnv, pos: i32, stop: i32, g: &JObject) -> HtsResult<()> {
        self.add(env, pos, stop, g)
    }
    fn as_variant<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        sample: &JObject,
        floor: bool,
    ) -> HtsResult<JObject<'j>> {
        self.toVariantContext(env, sample, floor)
    }
}
