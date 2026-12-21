//! Ordered statistics for flow quality and ground truth reports.
#![allow(non_snake_case)]

use crate::{
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    logging_utils,
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject, JStaticMethodID, JString, JValue},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::cell::OnceCell;

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.groundtruth.SeriesStats";

pub struct SeriesStats {
    last: f64,
    count: i32,
    sum: f64,
    min: f64,
    max: f64,
    bins: OnceCell<GlobalRef>,
    intCount: i32,
    auxBins: OnceCell<GlobalRef>,
    methods: OnceCell<AddMethods>,
}

impl Default for SeriesStats {
    fn default() -> Self {
        Self {
            last: f64::NAN,
            count: 0,
            sum: 0.0,
            min: f64::NAN,
            max: f64::NAN,
            bins: OnceCell::new(),
            intCount: 0,
            auxBins: OnceCell::new(),
            methods: OnceCell::new(),
        }
    }
}

// Each read contributes several observations per base. Bind the three static
// methods once per series, keeping their exact defining classes alive.
struct AddMethods {
    math: GlobalRef,
    min: JStaticMethodID,
    max: JStaticMethodID,
    double: GlobalRef,
    valueOf: JStaticMethodID,
}

impl AddMethods {
    fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let math = env.find_class("java/lang/Math")?;
        let double = env.find_class("java/lang/Double")?;
        Ok(Self {
            math: env.new_global_ref(&math)?,
            min: env.get_static_method_id(&math, "min", "(DD)D")?,
            max: env.get_static_method_id(&math, "max", "(DD)D")?,
            double: env.new_global_ref(&double)?,
            valueOf: env.get_static_method_id(&double, "valueOf", "(D)Ljava/lang/Double;")?,
        })
    }

    fn update(&self, env: &mut JNIEnv, min: &mut f64, max: &mut f64, v: f64) -> HtsResult<()> {
        let arg = JValue::Double(v).as_jni();
        // SAFETY: both IDs came from the pinned Math class with descriptor
        // (DD)D. Preserve Java's handling of signed zero and NaN.
        unsafe {
            *min = env
                .call_static_method_unchecked(
                    &self.math,
                    self.min,
                    ReturnType::Primitive(Primitive::Double),
                    &[JValue::Double(*min).as_jni(), arg],
                )?
                .d()?;
            *max = env
                .call_static_method_unchecked(
                    &self.math,
                    self.max,
                    ReturnType::Primitive(Primitive::Double),
                    &[JValue::Double(*max).as_jni(), arg],
                )?
                .d()?;
        }
        Ok(())
    }

    fn key<'j>(&self, env: &mut JNIEnv<'j>, v: f64) -> HtsResult<JObject<'j>> {
        // SAFETY: valueOf is Double.valueOf(double), anchored above.
        Ok(unsafe {
            env.call_static_method_unchecked(
                &self.double,
                self.valueOf,
                ReturnType::Object,
                &[JValue::Double(v).as_jni()],
            )?
            .l()?
        })
    }
}

fn integer<'j>(env: &mut JNIEnv<'j>, v: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[v.into()],
        )?
        .l()?)
}

fn number<'j>(env: &mut JNIEnv<'j>, v: f64, intKeys: bool) -> HtsResult<JObject<'j>> {
    if intKeys {
        integer(env, v as i32)
    } else {
        Ok(env
            .call_static_method(
                "java/lang/Double",
                "valueOf",
                "(D)Ljava/lang/Double;",
                &[v.into()],
            )?
            .l()?)
    }
}

fn map<'a>(
    env: &mut JNIEnv,
    slot: &'a OnceCell<GlobalRef>,
    class: &str,
) -> HtsResult<&'a JObject<'static>> {
    if slot.get().is_none() {
        let value = env.new_object(class, "()V", &[])?;
        let value = env.auto_local(value);
        let _ = slot.set(env.new_global_ref(&*value)?);
    }
    Ok(slot.get().expect("map initialized").as_obj())
}

impl SeriesStats {
    pub fn csvWrite(&self, env: &mut JNIEnv, path: &str) -> HtsResult<()> {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let logger = logging_utils::getLogger(env, OWNER)?;
            let digest = self.toDigest(env)?;
            let path = env.new_string(path)?;
            let message = logging_utils::formatJava(
                env,
                "Writing SeriesStats %s into %s",
                &[&digest, &path],
            )?;
            invoke!(
                env,
                &logger,
                "info",
                "(Ljava/lang/String;)V",
                &[(&message).into()]
            )?;
            let pw = env
                .new_object(
                    "java/io/PrintWriter",
                    "(Ljava/lang/String;)V",
                    &[(&path).into()],
                )
                .at_pending(env, Site::new(OWNER, "csvWrite", "SeriesStats.java", 30))?;
            let header = env.new_string("value,count")?;
            invoke!(
                env,
                &pw,
                "println",
                "(Ljava/lang/String;)V",
                &[(&header).into()]
            )?;
            let intKeys = self.isIntKeys();
            self.visit(env, |env, key, binSize| {
                let count = integer(env, binSize)?;
                let line = if intKeys {
                    let value = invoke!(env, key, "intValue", "()I", &[])?.i()?;
                    let value = integer(env, value)?;
                    logging_utils::formatJava(env, "%d,%d", &[&value, &count])?
                } else {
                    logging_utils::formatJava(env, "%f,%d", &[key, &count])?
                };
                invoke!(
                    env,
                    &pw,
                    "println",
                    "(Ljava/lang/String;)V",
                    &[(&line).into()]
                )?;
                Ok(true)
            })?;
            invoke!(env, &pw, "close", "()V", &[])?;
            Ok(())
        })
    }

    pub fn addInt(&mut self, env: &mut JNIEnv, v: i32) -> HtsResult<()> {
        self.add(env, f64::from(v))?;
        self.intCount = self.intCount.wrapping_add(1);
        Ok(())
    }

    pub fn add(&mut self, env: &mut JNIEnv, v: f64) -> HtsResult<()> {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            if self.methods.get().is_none() {
                let _ = self.methods.set(AddMethods::new(env)?);
            }
            let methods = self.methods.get().expect("add methods initialized");
            self.last = v;
            self.sum += v;
            if self.count > 0 {
                methods.update(env, &mut self.min, &mut self.max, v)?;
            } else {
                self.min = v;
                self.max = v;
            }
            self.count = self.count.wrapping_add(1);

            let key = methods.key(env, v)?;
            let bins = self.getBins(env)?;
            if invoke!(
                env,
                bins,
                "containsKey",
                "(Ljava/lang/Object;)Z",
                &[(&key).into()]
            )?
            .z()?
            {
                let n = invoke!(
                    env,
                    bins,
                    "get",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into()]
                )?
                .l()?;
                invoke!(env, &n, "incrementAndGet", "()I", &[])?;
            } else {
                let n = env.new_object(
                    "java/util/concurrent/atomic/AtomicInteger",
                    "(I)V",
                    &[1.into()],
                )?;
                invoke!(
                    env,
                    bins,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&key).into(), (&n).into()]
                )?;
            }
            Ok(())
        })
    }

    pub fn getLast(&self) -> f64 {
        self.last
    }

    pub fn getCount(&self) -> i32 {
        self.count
    }

    pub fn getMin(&self) -> f64 {
        if self.count != 0 {
            self.min
        } else {
            f64::NAN
        }
    }

    pub fn getMax(&self) -> f64 {
        if self.count != 0 {
            self.max
        } else {
            f64::NAN
        }
    }

    pub fn getUniq(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let bins = self.getBins(env)?;
        Ok(invoke!(env, bins, "size", "()I", &[])?.i()?)
    }

    pub fn getMean(&self) -> f64 {
        if self.count != 0 {
            self.sum / f64::from(self.count)
        } else {
            f64::NAN
        }
    }

    pub fn getMedian(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        self.getPercentile(env, 50.0)
    }

    pub fn getPercentile(&self, env: &mut JNIEnv, precentile: f64) -> HtsResult<f64> {
        match self.count {
            0 => return Ok(f64::NAN),
            1 => return Ok(self.getLast()),
            _ => {}
        }
        // Java casts toward zero, saturates outside int range and maps NaN
        // to zero. The median uses the upper middle observation.
        let percentileIndex = (f64::from(self.count) * precentile / 100.0) as i32;
        let mut index = 0i32;
        let mut found = None;
        self.visit(env, |env, key, binSize| {
            let end = index.wrapping_add(binSize);
            if percentileIndex >= index && percentileIndex < end {
                found = Some(invoke!(env, key, "doubleValue", "()D", &[])?.d()?);
                return Ok(false);
            }
            index = end;
            Ok(true)
        })?;
        if let Some(v) = found {
            return Ok(v);
        }
        let bins = self.getBins(env)?;
        let last = invoke!(env, bins, "lastKey", "()Ljava/lang/Object;", &[])?.l()?;
        let last = env.auto_local(last);
        Ok(invoke!(env, &*last, "doubleValue", "()D", &[])?.d()?)
    }

    pub fn getStd(&self, env: &mut JNIEnv) -> HtsResult<f64> {
        if self.count == 0 {
            return Ok(f64::NAN);
        }
        let mean = self.getMean();
        let mut vsum = 0.0;
        self.visit(env, |env, key, binSize| {
            let value = invoke!(env, key, "doubleValue", "()D", &[])?.d()?;
            let square = env
                .call_static_method(
                    "java/lang/Math",
                    "pow",
                    "(DD)D",
                    &[(value - mean).into(), 2.0f64.into()],
                )?
                .d()?;
            vsum += square * f64::from(binSize);
            Ok(true)
        })?;
        let variance = vsum / f64::from(self.count);
        Ok(env
            .call_static_method("java/lang/Math", "sqrt", "(D)D", &[variance.into()])?
            .d()?)
    }

    pub fn getBins(&self, env: &mut JNIEnv) -> HtsResult<&JObject<'static>> {
        map(env, &self.bins, "java/util/TreeMap")
    }

    pub fn getAuxBins(&self, env: &mut JNIEnv) -> HtsResult<&JObject<'static>> {
        map(env, &self.auxBins, "java/util/LinkedHashMap")
    }

    pub fn toDigest<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JString<'j>> {
        let text = env.with_local_frame_returning_local(12, |env| -> HtsResult<_> {
            let intKeys = self.isIntKeys();
            let count = integer(env, self.getCount())?;
            let min = number(env, self.getMin(), intKeys)?;
            let max = number(env, self.getMax(), intKeys)?;
            let median = self.getMedian(env)?;
            let median = number(env, median, intKeys)?;
            let size = self.getUniq(env)?;
            let size = integer(env, size)?;
            let pattern = if intKeys {
                "count=%d, min=%d, max=%d, median=%d, bin.count=%d"
            } else {
                "count=%d, min=%f, max=%f, median=%f, bin.count=%d"
            };
            Ok(
                logging_utils::formatJava(env, pattern, &[&count, &min, &max, &median, &size])?
                    .into(),
            )
        })?;
        Ok(text.into())
    }

    fn isIntKeys(&self) -> bool {
        self.count == self.intCount
    }

    // Avoid copying or reordering the map. A report may contain millions of
    // distinct floating-point bins, so bound JNI locals to one entry.
    fn visit(
        &self,
        env: &mut JNIEnv,
        mut next: impl FnMut(&mut JNIEnv, &JObject, i32) -> HtsResult<bool>,
    ) -> HtsResult<()> {
        let bins = self.getBins(env)?;
        env.with_local_frame(4, |env| -> HtsResult<()> {
            let entries = invoke!(env, bins, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
            let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let more = env.with_local_frame(16, |env| -> HtsResult<bool> {
                    let entry = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                    let key = invoke!(env, &entry, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
                    let n = invoke!(env, &entry, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
                    let binSize = invoke!(env, &n, "get", "()I", &[])?.i()?;
                    next(env, &key, binSize)
                })?;
                if !more {
                    break;
                }
            }
            Ok(())
        })
    }
}
