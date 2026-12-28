//! Coordinate comparison uses assigned positions, irrespective of the unmapped flag.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke, read_utils::getAssignedReferenceIndex, reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};
pub fn compareCoordinates(
    env: &mut JNIEnv,
    first: &JObject,
    second: &JObject,
    header: &JObject,
) -> HtsResult<i32> {
    let a = getAssignedReferenceIndex(env, first, header)?;
    let b = getAssignedReferenceIndex(env, second, header)?;
    if a == -1 {
        return Ok(i32::from(b != -1));
    }
    if b == -1 {
        return Ok(-1);
    }
    if a != b {
        return Ok(a.wrapping_sub(b));
    }
    let first = invoke!(env, first, "getAlignmentStart", "()I", &[])?.i()?;
    let second = invoke!(env, second, "getAlignmentStart", "()I", &[])?.i()?;
    Ok(first.cmp(&second) as i32)
}

use crate::{
    read_utils::{getMateReferenceIndex, getSAMFlagsForRead},
    reference_types::Failure,
    sam_record_read::{Methods, ReadData},
};
use jni::objects::GlobalRef;

pub struct ReadCoordinateComparator {
    header: GlobalRef,
    methods: Methods,
}

impl ReadCoordinateComparator {
    pub fn new(env: &mut JNIEnv, header: &JObject) -> HtsResult<Self> {
        Self::withMethods(env, header, None)
    }

    // Preparation and sorting run in the same region. Reuse the SAM bindings
    // already resolved there, never the per-record ReadData or its local refs.
    pub(crate) fn withMethods(
        env: &mut JNIEnv,
        header: &JObject,
        methods: Option<Methods>,
    ) -> HtsResult<Self> {
        if header.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: header must be non-null".into(),
            ));
        }
        let methods = match methods {
            Some(methods) => methods,
            None => env.with_local_frame(48, Methods::new)?,
        };
        Ok(Self {
            header: env.new_global_ref(header)?,
            methods,
        })
    }
    pub(crate) fn samMethods(&self) -> &Methods {
        &self.methods
    }
    pub fn compare(&self, env: &mut JNIEnv, first: &JObject, second: &JObject) -> HtsResult<i32> {
        let header = self.header.as_obj();
        let coordinates = compareCoordinates(env, first, second, header)?;
        if coordinates != 0 {
            return Ok(coordinates);
        }
        self.compareAfterCoordinates(env, first, second)
    }

    pub(crate) fn compareAfterCoordinates(
        &self,
        env: &mut JNIEnv,
        first: &JObject,
        second: &JObject,
    ) -> HtsResult<i32> {
        env.with_local_frame(32, |env| {
            let reverse = |env: &mut JNIEnv, read: &JObject| -> HtsResult<bool> {
                Ok(invoke!(env, read, "getReadNegativeStrandFlag", "()Z", &[])?.z()?)
            };
            let strand = reverse(env, first)?.cmp(&reverse(env, second)?) as i32;
            if strand != 0 {
                return Ok(strand);
            }
            let left = invoke!(env, first, "getReadName", "()Ljava/lang/String;", &[])?.l()?;
            if !left.is_null() {
                let right =
                    invoke!(env, second, "getReadName", "()Ljava/lang/String;", &[])?.l()?;
                if !right.is_null() {
                    // Java String.compareTo returns the raw UTF-16 difference, not just its sign.
                    let order = invoke!(
                        env,
                        &left,
                        "compareTo",
                        "(Ljava/lang/String;)I",
                        &[(&right).into()]
                    )?
                    .i()?;
                    if order != 0 {
                        return Ok(order);
                    }
                }
            }
            let flags = self.flags(env, first)?;
            let other = self.flags(env, second)?;
            if flags != other {
                return Ok(flags.cmp(&other) as i32);
            }
            let mq = |env: &mut JNIEnv, read: &JObject| -> HtsResult<i32> {
                Ok(invoke!(env, read, "getMappingQuality", "()I", &[])?.i()?)
            };
            let quality = mq(env, first)?.cmp(&mq(env, second)?) as i32;
            if quality != 0 {
                return Ok(quality);
            }
            if flags & 1 != 0 {
                let mate = self
                    .mateIndex(env, first)?
                    .cmp(&self.mateIndex(env, second)?) as i32;
                if mate != 0 {
                    return Ok(mate);
                }
                // Both mate starts are UNSET_POSITION when both normalized mate flags are unmapped.
                if flags & 8 == 0 {
                    let start = |env: &mut JNIEnv, read: &JObject| -> HtsResult<i32> {
                        Ok(invoke!(env, read, "getMateAlignmentStart", "()I", &[])?.i()?)
                    };
                    let delta = start(env, first)?.cmp(&start(env, second)?) as i32;
                    if delta != 0 {
                        return Ok(delta);
                    }
                }
            }
            let length = |env: &mut JNIEnv, read: &JObject| -> HtsResult<i32> {
                Ok(invoke!(env, read, "getInferredInsertSize", "()I", &[])?.i()?)
            };
            Ok(length(env, first)?.cmp(&length(env, second)?) as i32)
        })
    }
    fn flags(&self, env: &mut JNIEnv, record: &JObject) -> HtsResult<i32> {
        let obj = env.new_local_ref(record)?;
        getSAMFlagsForRead(&mut ReadData::new(env, &self.methods, obj)?)
    }
    fn mateIndex(&self, env: &mut JNIEnv, record: &JObject) -> HtsResult<i32> {
        let obj = env.new_local_ref(record)?;
        getMateReferenceIndex(
            &mut ReadData::new(env, &self.methods, obj)?,
            self.header.as_obj(),
        )
    }
}
