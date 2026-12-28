//! Produce and combine allele-specific rank sums using the default GATK histogram.
#![allow(non_snake_case)]
pub use crate::histogram::Histogram;
use crate::{
    allele_specific_annotation_data::{check_reference, decimal},
    annotation_values::{empty_map, put, string_key},
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
};
use crate::{
    allele_specific_annotation_data::{fields, parse_double, parse_int, RawData},
    allele_subsetting_utils::MappingError,
};
use jni::{
    errors::Error,
    objects::{JObject, JString},
    JNIEnv,
};

fn accumulate(
    env: &mut JNIEnv,
    value: &str,
    histograms: &mut [Histogram],
    mut target: impl FnMut(&mut JNIEnv, usize) -> jni::errors::Result<Option<usize>>,
) -> Result<(), MappingError> {
    if value.is_empty() {
        env.throw_new(
            "java/lang/StringIndexOutOfBoundsException",
            "Index 0 out of bounds for length 0",
        )?;
        return Err(Error::JavaException.into());
    }
    let unwrapped;
    let raw = if value.starts_with('[') {
        if value.len() == 1 {
            env.throw_new(
                "java/lang/StringIndexOutOfBoundsException",
                "begin 1, end 0, length 1",
            )?;
            return Err(Error::JavaException.into());
        }
        unwrapped = value
            .chars()
            .skip(1)
            .take(value.chars().count().saturating_sub(2))
            .collect::<String>();
        &unwrapped
    } else {
        value
    };
    for (i, s) in fields(raw, '|').into_iter().enumerate() {
        let pos = target(env, i)?;
        // Parse dropped alleles too, preserving validation failures.
        let mut discarded = Histogram::default();
        let histogram = match pos {
            Some(k) => &mut histograms[k],
            None => &mut discarded,
        };
        let entries = fields(s, ',');
        for j in (0..entries.len()).step_by(2) {
            if entries[j].is_empty() {
                continue;
            }
            let value = parse_double(env, entries[j])?;
            if value.is_nan() {
                continue;
            }
            let Some(count) = entries.get(j + 1) else {
                env.throw_new(
                    "java/lang/ArrayIndexOutOfBoundsException",
                    format!("Index {} out of bounds for length {}", j + 1, entries.len()),
                )?;
                return Err(Error::JavaException.into());
            };
            if !count.is_empty() {
                let n = parse_int(env, count)?;
                histogram.add(env, value, n)?;
            }
        }
    }
    Ok(())
}
pub(crate) fn combineRawData(env: &mut JNIEnv, data: &RawData) -> Result<String, MappingError> {
    let mut histograms = vec![Histogram::default(); data.count];
    for row in &data.rows {
        accumulate(env, &row.value, &mut histograms, |env, i| {
            row.target(env, i)
        })?;
    }
    let mut out = String::new();
    for (i, h) in histograms.iter().enumerate() {
        if i == data.reference {
            continue;
        }
        if i != 0 {
            out.push('|')
        }
        if !h.isEmpty() {
            out.push_str(&h.toString(env)?)
        }
    }
    Ok(out)
}

/// The original alleles are all initialized, even when split() omits trailing empty fields.
pub fn parseRawDataString(
    env: &mut JNIEnv,
    value: &str,
    count: usize,
) -> HtsResult<Vec<Histogram>> {
    let mut data = vec![Histogram::default(); count];
    accumulate(env, value, &mut data, |env, i| {
        if i >= count {
            env.throw_new(
                "java/lang/IndexOutOfBoundsException",
                format!("Index {i} out of bounds for length {count}"),
            )?;
            return Err(Error::JavaException);
        }
        Ok(Some(i))
    })
    .map_err(mappingFailure)?;
    Ok(data)
}

fn mappingFailure(e: MappingError) -> Failure {
    match e {
        MappingError::Jni(e) => e.into(),
        MappingError::Java(msg) => Failure(3, msg),
        MappingError::UserException(msg) => Failure(2, msg),
        MappingError::BadInput(failure) => failure,
    }
}

fn outputSingletonValueAsHistogram(env: &mut JNIEnv, z: f64) -> HtsResult<String> {
    let mut h = Histogram::default();
    // Histogram.add(Double) skips NaN. Its counted overload does not.
    if !z.is_nan() {
        h.add(env, z, 1).map_err(mappingFailure)?;
    }
    Ok(h.toString(env)?)
}

pub(crate) fn annotateRawDataWithLikelihoods(
    env: &mut JNIEnv,
    vc: &JObject,
    reads: &crate::variant_annotator_engine::ReadLikelihoods,
    test: crate::rank_sum_test::RankSumTest,
) -> HtsResult<String> {
    if invoke!(env, vc, "getNSamples", "()I", &[])?.i()? != 1 {
        return Err(Failure(3, "java.lang.IllegalStateException: Calculating raw data for allele-specific rank sums requires variant context input with exactly one sample, as in a gVCF.".into()));
    }
    let likelihoods = reads.likelihoods;
    let mut values = vec![Vec::new(); likelihoods.allele_count];
    test.forEachUsableValue(env, reads.variant, likelihoods, |row, value| {
        values[row].push(f64::from(value as i32));
    })?;
    let rows = reads.variant.allele_rows;
    let reference = likelihoods.reference.filter(|r| rows.contains(r))
        .ok_or_else(|| Failure(3, "Missing reference in allele-specific rank sum".into()))?;
    // MannWhitneyU sorts both inputs. Reusing the sorted reference across
    // alternates preserves its multiplicities without copying it each time.
    let mut refs = std::mem::take(&mut values[reference]);
    let mut output = String::new();
    for (i, &row) in rows.iter().enumerate() {
        if row == reference {
            continue;
        }
        if i != 0 {
            output.push('|');
        }
        // With no REF evidence Java emits an empty field for each ALT.
        // With REF but no ALT it emits the empty histogram ("NaN").
        if !refs.is_empty() {
            let score = reads.rankSum.testFirstDominates(env, &mut values[row], &mut refs)?;
            output.push_str(&outputSingletonValueAsHistogram(env, score.z)?);
        }
    }
    Ok(output)
}

pub(crate) fn annotateRawData<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(empty_map(env)?)
}

fn makeReducedAnnotationString(
    env: &mut JNIEnv,
    alleles: &JObject,
    original: &JObject,
    medians: &[Option<f64>],
) -> HtsResult<(String, Vec<usize>)> {
    let size = invoke!(env, alleles, "size", "()I", &[])?.i()?;
    let mut result = String::new();
    let mut projected = Vec::new();
    for i in 1..size {
        if !result.is_empty() {
            result.push(',');
        }
        let alt = invoke!(env, alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let alt = env.auto_local(alt);
        let index = invoke!(
            env,
            original,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&*alt).into()]
        )?
        .i()? as usize;
        projected.push(index);
        match medians.get(index) {
            Some(Some(value)) => result.push_str(&decimal(env, "%.3f", *value)?),
            Some(None) => result.push('.'),
            None => {
                let name = env.with_local_frame(4, |env| text(env, &alt, "getDisplayString"))?;
                crate::logging_utils::log(env,"org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_RankSumTest","warn",&format!("VC allele not found in annotation alleles -- maybe there was trimming?  Allele {name} will be marked as missing."))?;
                result.push('.');
            }
        }
    }
    Ok((result, projected))
}

fn makeCombinedAnnotationString(
    env: &mut JNIEnv,
    projected: &[usize],
    data: &[Histogram],
) -> HtsResult<String> {
    let mut result = String::new();
    for &i in projected {
        result.push('|');
        // The original subsequently dereferences the missing histogram after warning.
        let histogram=data.get(i).ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.Histogram.isEmpty()\" because \"alleleValue\" is null".into()))?;
        if !histogram.isEmpty() {
            result.push_str(&histogram.toString(env)?);
        }
    }
    Ok(result)
}

pub fn finalizeRawData<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    originalVC: &JObject,
    rawKey: &str,
    key: &str,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(18, |env| {
        let result = env.new_object("java/util/HashMap", "()V", &[])?;
        let primary = string_key(env, rawKey)?;
        if !invoke!(
            env,
            vc,
            "hasAttribute",
            "(Ljava/lang/String;)Z",
            &[(&primary).into()]
        )?
        .z()?
        {
            return Ok(result);
        }
        let value = invoke!(
            env,
            vc,
            "getAttributeAsString",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&primary).into(), (&JObject::null()).into()]
        )?
        .l()?;
        if value.is_null() {
            return Ok(result);
        }
        let value: String = env.get_string(<&JString>::from(&value))?.into();
        let original = invoke!(env, originalVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        check_reference(env, &original)?;
        let n = invoke!(env, &original, "size", "()I", &[])?.i()? as usize;
        let data = parseRawDataString(env, &value, n)?;
        if n == 1 {
            return Ok(result);
        }
        let mut medians = vec![None; n];
        // HTSJDK VariantContext puts the reference allele at index zero.
        for i in 1..n {
            medians[i] = data[i].median();
        }
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let (reduced, projected) = makeReducedAnnotationString(env, &alleles, &original, &medians)?;
        let reduced = env.new_string(reduced)?;
        put(env, &result, key, &reduced)?;
        let combined = makeCombinedAnnotationString(env, &projected, &data)?;
        let combined = env.new_string(combined)?;
        put(env, &result, rawKey, &combined)?;
        Ok(result)
    })
}
