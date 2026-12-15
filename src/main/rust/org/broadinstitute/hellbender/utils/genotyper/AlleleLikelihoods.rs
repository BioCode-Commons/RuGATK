//! GATK 4.7.0.0 evidence counts and default reference-priority allele assignment.
#![allow(non_snake_case)]

use jni::{
    errors::{Error, Result},
    objects::{GlobalRef, JFieldID, JObject, JObjectArray},
    signature::{Primitive, ReturnType},
    JNIEnv,
};
use std::sync::OnceLock;

// Outside the range of Java's signed int sum. The JVM then calls the original
// JDK Stream chain, including its exact virtual callbacks and exceptions.
pub const USE_JDK_STREAM: i64 = i64::MIN;

struct ArrayListLayout {
    class: GlobalRef,
    size: JFieldID,
    elements: JFieldID,
    modifications: JFieldID,
}

fn discover(env: &mut JNIEnv) -> Result<ArrayListLayout> {
    let array = env.find_class("java/util/ArrayList")?;
    let parent = env.find_class("java/util/AbstractList")?;
    Ok(ArrayListLayout {
        class: env.new_global_ref(&array)?,
        size: env.get_field_id(&array, "size", "I")?,
        elements: env.get_field_id(&array, "elementData", "[Ljava/lang/Object;")?,
        modifications: env.get_field_id(parent, "modCount", "I")?,
    })
}

fn layout(env: &mut JNIEnv) -> Result<Option<&'static ArrayListLayout>> {
    static LAYOUT: OnceLock<Option<ArrayListLayout>> = OnceLock::new();
    if let Some(ready) = LAYOUT.get() {
        return Ok(ready.as_ref());
    }
    // A compatible Java runtime may implement the public ArrayList contract
    // with different private fields. In that case use its original Stream.
    let resolved = match discover(env) {
        Ok(fields) => Some(fields),
        Err(Error::FieldNotFound { .. }) => None,
        Err(Error::JavaException) => {
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&cause, "java/lang/NoSuchFieldError")? {
                env.throw(cause)?;
                return Err(Error::JavaException);
            }
            None
        }
        Err(error) => return Err(error),
    };
    let _ = LAYOUT.set(resolved);
    Ok(LAYOUT
        .get()
        .expect("initialized bootstrap ArrayList layout")
        .as_ref())
}

impl ArrayListLayout {
    fn exact(&self, env: &mut JNIEnv, object: &JObject, release: bool) -> Result<bool> {
        if object.is_null() {
            return Ok(false);
        }
        let observed = env.get_object_class(object)?;
        let exact = env.is_same_object(&observed, self.class.as_obj())?;
        if release {
            env.delete_local_ref(observed)?;
        }
        Ok(exact)
    }
    fn size(&self, env: &mut JNIEnv, object: &JObject) -> Result<i32> {
        env.get_field_unchecked(object, self.size, ReturnType::Primitive(Primitive::Int))?
            .i()
    }
    fn modifications(&self, env: &mut JNIEnv, object: &JObject) -> Result<i32> {
        env.get_field_unchecked(
            object,
            self.modifications,
            ReturnType::Primitive(Primitive::Int),
        )?
        .i()
    }
}

pub fn evidenceCount(env: &mut JNIEnv, by_sample: &JObject) -> Result<i64> {
    if by_sample.is_null() {
        return Ok(USE_JDK_STREAM);
    }
    let Some(fields) = layout(env)? else {
        return Ok(USE_JDK_STREAM);
    };
    if !fields.exact(env, by_sample, false)? {
        return Ok(USE_JDK_STREAM);
    }
    let before = fields.modifications(env, by_sample)?;
    let n = fields.size(env, by_sample)?;
    let raw = env
        .get_field_unchecked(by_sample, fields.elements, ReturnType::Object)?
        .l()?;
    if raw.is_null() {
        return Ok(USE_JDK_STREAM);
    }
    let array = JObjectArray::from(raw);
    if n < 0 || n > env.get_array_length(&array)? {
        return Ok(USE_JDK_STREAM);
    }
    let mut sum = 0_i32;
    // The inner list's length is the number of reads. No read is visited,
    // copied, dereferenced or converted to a Rust collection.
    // JNI frees local references together when evidenceCount returns. For
    // small sample sets, that frame stays below its 16 guaranteed slots.
    // Larger sets release the two per-sample references as they iterate.
    let release = n > 3;
    for index in 0..n {
        let sample = env.get_object_array_element(&array, index)?;
        if !fields.exact(env, &sample, release)? {
            return Ok(USE_JDK_STREAM);
        }
        sum = sum.wrapping_add(fields.size(env, &sample)?);
        if release {
            env.delete_local_ref(sample)?;
        }
    }
    if fields.modifications(env, by_sample)? != before {
        return Ok(USE_JDK_STREAM);
    }
    Ok(i64::from(sum))
}

use crate::likelihood_matrix::LikelihoodMatrix;

pub const LOG_10_INFORMATIVE_THRESHOLD: f64 = 0.2;

#[derive(Clone, Copy, Debug)]
pub struct BestAllele {
    pub allele: Option<usize>,
    pub second_best_allele: Option<usize>,
    pub likelihood: f64,
    pub secondBestLikelihood: f64,
    pub confidence: f64,
}

impl BestAllele {
    pub fn isInformative(&self) -> bool {
        // This test always uses the log10 constant, even on natural-log matrices.
        self.confidence > LOG_10_INFORMATIVE_THRESHOLD
    }
}

/// Default reference-priority overload for one sample. Evidence index is
/// the position in the returned iterator. Allele indices refer to matrix rows.
pub fn bestAllelesBreakingTies<'a>(
    env: &mut JNIEnv,
    matrix: LikelihoodMatrix<'a>,
    reference: Option<usize>,
    isNaturalLog: bool,
) -> Result<impl Iterator<Item = BestAllele> + 'a> {
    let threshold = if isNaturalLog {
        static NATURAL_LOG_INFORMATIVE_THRESHOLD: OnceLock<f64> = OnceLock::new();
        if let Some(value) = NATURAL_LOG_INFORMATIVE_THRESHOLD.get() {
            *value
        } else {
            let value = LOG_10_INFORMATIVE_THRESHOLD * crate::natural_log_utils::unary(env, "log", 10.0)?;
            *NATURAL_LOG_INFORMATIVE_THRESHOLD.get_or_init(|| value)
        }
    } else {
        LOG_10_INFORMATIVE_THRESHOLD
    };
    let rows = matrix.rows();
    Ok((0..matrix.evidenceCount() as usize)
        .map(move |r| searchBestAllele(rows, r, reference, threshold)))
}

fn searchBestAllele(
    rows: &[&[f64]], r: usize, reference: Option<usize>, threshold: f64,
) -> BestAllele {
    if rows.is_empty() {
        return BestAllele {
            allele: None, second_best_allele: None,
            likelihood: f64::NEG_INFINITY, secondBestLikelihood: f64::NEG_INFINITY,
            confidence: 0.0,
        };
    }
    let mut best = 0;
    let mut second = 0;
    let mut top = rows[0][r];
    let mut runner_up = f64::NEG_INFINITY;
    for (a, row) in rows.iter().enumerate().skip(1) {
        let candidate = row[r];
        if candidate > top {
            second = best;
            best = a;
            runner_up = top;
            top = candidate;
        } else if candidate > runner_up {
            second = a;
            runner_up = candidate;
        }
    }
    // Only the reference can have strictly higher priority in the default
    // overload. Compare to the original maximum, then reload both scores.
    if top - runner_up < threshold {
        if let Some(a) = reference.filter(|&a| a != best && a < rows.len()) {
            let difference = top - rows[a][r];
            if difference <= threshold || difference.is_nan() {
                second = best;
                best = a;
            }
        }
    }
    let likelihood = rows[best][r];
    let secondBestLikelihood = if second == best { f64::NEG_INFINITY } else { rows[second][r] };
    BestAllele {
        allele: Some(best), second_best_allele: Some(second), likelihood, secondBestLikelihood,
        confidence: if likelihood == secondBestLikelihood { 0.0 } else { likelihood - secondBestLikelihood },
    }
}

/// A sample view of an AlleleLikelihoods. The List<Allele> uses the row
/// order of the matrix, not necessarily the order of the final variant.
pub struct SampleLikelihoods<'a, 'j> {
    pub sample: &'a str,
    pub alleles: &'a JObject<'j>,
    pub matrix: LikelihoodMatrix<'a>,
    pub natural_log: bool,
}

impl SampleLikelihoods<'_, '_> {
    pub(crate) fn validateSample(
        &self,
        env: &mut JNIEnv,
        genotype: &JObject,
    ) -> crate::reference_types::HtsResult<()> {
        let name = crate::reference_types::text(env, genotype, "getSampleName")?;
        if self.sample != name {
            return Err(crate::reference_types::Failure(
                3,
                "java.lang.IllegalArgumentException: the index cannot be negative: -1".into(),
            ));
        }
        Ok(())
    }
}
