//! The two probability tests and aggregate updates in FilteringOutputStats.recordCall.
#![allow(non_snake_case)]

use jni::{
    errors::{Error, Result},
    objects::{JClass, JFieldID, JObject, WeakRef},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::sync::OnceLock;

pub fn isFiltered(probability: f64, threshold: f64) -> bool {
    probability > threshold
}

pub fn attributesFalseNegative(allele_probability: f64, threshold: f64) -> bool {
    const EPSILON: f64 = 1.0e-10;
    allele_probability > EPSILON && allele_probability > threshold - EPSILON
}

// The receiver can be a subclass. Resolve fields on their declaring class,
// supplied by the calling bytecode, and allow its class loader to be collected.
struct Fields {
    owner: WeakRef,
    pass: JFieldID,
    true_positives: JFieldID,
    false_positives: JFieldID,
    false_negatives: JFieldID,
}

impl Fields {
    fn resolve(env: &mut JNIEnv, owner: &JClass) -> Result<Self> {
        Ok(Self {
            owner: env.new_weak_ref(owner)?.ok_or(Error::NullPtr("FilteringOutputStats.class"))?,
            pass: env.get_field_id(owner, "pass", "I")?,
            true_positives: env.get_field_id(owner, "TPs", "D")?,
            false_positives: env.get_field_id(owner, "FPs", "D")?,
            false_negatives: env.get_field_id(owner, "FNs", "D")?,
        })
    }

    fn add(env: &mut JNIEnv, stats: &JObject, id: JFieldID, value: f64) -> Result<()> {
        let old = env.get_field_unchecked(stats, id, ReturnType::Primitive(Primitive::Double))?.d()?;
        env.set_field_unchecked(stats, id, (old + value).into())
    }

    fn record(&self, env: &mut JNIEnv, stats: &JObject, probability: f64, threshold: f64) -> Result<()> {
        if isFiltered(probability, threshold) {
            Self::add(env, stats, self.false_negatives, 1.0 - probability)
        } else {
            let pass = env.get_field_unchecked(stats, self.pass, ReturnType::Primitive(Primitive::Int))?.i()?;
            env.set_field_unchecked(stats, self.pass, pass.wrapping_add(1).into())?;
            Self::add(env, stats, self.false_positives, probability)?;
            Self::add(env, stats, self.true_positives, 1.0 - probability)
        }
    }
}

/// One global-count update in the second stream traversal of recordCall.
pub fn recordCall(env: &mut JNIEnv, stats: &JObject, owner: &JClass, probability: f64, threshold: f64) -> Result<()> {
    static FIRST: OnceLock<Fields> = OnceLock::new();
    if let Some(cached) = FIRST.get() {
        if cached.owner.is_same_object(env, owner)? {
            return cached.record(env, stats, probability, threshold);
        }
    }
    let fields = Fields::resolve(env, owner)?;
    match FIRST.set(fields) {
        Ok(()) => FIRST.get().expect("initialized field cache").record(env, stats, probability, threshold),
        Err(fields) => fields.record(env, stats, probability, threshold),
    }
}
