//! Reference bases with their inclusive interval. Whole-range access aliases the original array.
#![allow(non_snake_case)]
use crate::{
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef, JByteArray, JString},
    JNIEnv,
};

pub struct ReferenceBases {
    bases: GlobalRef,
    interval: SimpleInterval,
}

impl ReferenceBases {
    pub fn new(env: &JNIEnv, bases: &JByteArray, interval: SimpleInterval) -> HtsResult<Self> {
        if bases.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        let n = env.get_array_length(bases)?;
        if interval.size() != n {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: interval must have same length as bases, {interval} {},{n}",interval.size())));
        }
        Ok(Self {
            bases: env.new_global_ref(bases)?,
            interval,
        })
    }
    pub fn getBases(&self) -> &JByteArray<'static> {
        self.bases.as_obj().into()
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getSubset(&self, env: &mut JNIEnv, subsetInterval: SimpleInterval) -> HtsResult<Self> {
        if !self.interval.contains(Some(&subsetInterval)) {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Reference doesn't match input interval (asked for {subsetInterval} but we have {})",self.interval)));
        }
        let start = subsetInterval.getStart() - self.interval.getStart();
        let end = subsetInterval.getEnd() - self.interval.getStart();
        let value = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([BII)[B",
                &[self.bases.as_obj().into(), start.into(), (end + 1).into()],
            )?
            .l()?;
        let copy = env.auto_local(value);
        Self::new(env, (&*copy).into(), subsetInterval)
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        let bases = JString::from(
            env.call_static_method(
                "java/util/Arrays",
                "toString",
                "([B)Ljava/lang/String;",
                &[self.bases.as_obj().into()],
            )?
            .l()?,
        );
        let bases: String = env.get_string(&bases)?.into();
        Ok(format!(
            "ReferenceBases{{bases={bases}, interval={}}}",
            self.interval
        ))
    }
    pub fn equals(&self, env: &mut JNIEnv, other: Option<&Self>) -> HtsResult<bool> {
        let Some(that) = other else {
            return Ok(false);
        };
        if std::ptr::eq(self, that) {
            return Ok(true);
        }
        Ok(env
            .call_static_method(
                "java/util/Arrays",
                "equals",
                "([B[B)Z",
                &[self.bases.as_obj().into(), that.bases.as_obj().into()],
            )?
            .z()?
            && self.interval == that.interval)
    }
    pub fn hashCode(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let hash = env
            .call_static_method(
                "java/util/Arrays",
                "hashCode",
                "([B)I",
                &[self.bases.as_obj().into()],
            )?
            .i()?;
        Ok(hash.wrapping_mul(31).wrapping_add(self.interval.hashCode()))
    }
}
