//! Raw genotype counts from per-sample gVCFs, preserving GATK's Java collection contracts.
#![allow(non_snake_case)]
use crate::annotation_trace::{element, null_error};
use crate::gatk_vcf_constants::RAW_GENOTYPE_COUNT_KEY;
use crate::reducible_annotation_data as reducible;
use crate::raw_gt_types::RawGtTypes;
use jni::{
    errors::{Error, Result},
    objects::{JObject, JObjectArray, JThrowable},
    JNIEnv,
};

const RAW_CLASS: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.RawGtCount";
const BAD_INPUT: &str = "org/broadinstitute/hellbender/exceptions/UserException$BadInput";

fn boxed<'j>(env: &mut JNIEnv<'j>, value: i32) -> Result<JObject<'j>> {
    env.call_static_method(
        "java/lang/Integer",
        "valueOf",
        "(I)Ljava/lang/Integer;",
        &[value.into()],
    )?
    .l()
}

/// Accept the common VCF spellings 0,1,0 and [0, 1, 0]. All other input
/// uses the release JDK parser, including Unicode digits and malformed records.
fn canonical_counts(units: &[u16]) -> Option<[i32; 3]> {
    let units = match units {
        [91, inner @ .., 93] => inner,
        _ => units,
    };
    let mut fields = units.split(|&unit| unit == u16::from(b','));
    let mut counts = [0i32; 3];
    for (index, count) in counts.iter_mut().enumerate() {
        let mut digits = fields.next()?;
        if index != 0 {
            while let [32, rest @ ..] = digits {
                digits = rest;
            }
        }
        if digits.is_empty() {
            return None;
        }
        for &unit in digits {
            let digit = unit.checked_sub(u16::from(b'0'))?;
            if digit > 9 {
                return None;
            }
            *count = count.checked_mul(10)?.checked_add(i32::from(digit))?;
        }
    }
    fields.next().is_none().then_some(counts)
}

fn read_canonical_counts(env: &mut JNIEnv, raw: &JObject) -> Result<Option<[i32; 3]>> {
    let mut units = [0u16; 36];
    let jni = env.get_native_interface();
    // The caller checked that this non-null String came from getRawData().
    // Read a bounded UTF-16 region without allocating or pinning the JVM string.
    unsafe {
        let length = (**jni).GetStringLength.ok_or(Error::NullPtr("GetStringLength"))?(jni, raw.as_raw());
        if !(5..=units.len() as i32).contains(&length) {
            return Ok(None);
        }
        (**jni).GetStringRegion.ok_or(Error::NullPtr("GetStringRegion"))?(
            jni, raw.as_raw(), 0, length, units.as_mut_ptr(),
        );
        if env.exception_check()? {
            return Err(Error::JavaException);
        }
        Ok(canonical_counts(&units[..length as usize]))
    }
}

fn parseRawDataString<'j>(
    env: &mut JNIEnv<'j>,
    raw: &JObject,
    types: &RawGtTypes,
    location: &mut Location,
) -> Result<JObject<'j>> {
    location.line = 74;
    if raw.is_null() {
        return null_error(
            env,
            "Cannot invoke \"String.trim()\" because \"rawDataString\" is null",
        );
    }
    if let Some(values) = read_canonical_counts(env, raw)? {
        location.line = 81;
        return types.count_list(env, values);
    }
    let trimmed = env
        .call_method(raw, "trim", "()Ljava/lang/String;", &[])?
        .l()?;
    let brackets = env.new_string("\\[|\\]")?;
    let empty = env.new_string("")?;
    let cleaned = env
        .call_method(
            trimmed,
            "replaceAll",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&brackets).into(), (&empty).into()],
        )?
        .l()?;
    let delimiter = env.new_string(", *")?;
    let fields = JObjectArray::from(
        env.call_method(
            cleaned,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&delimiter).into()],
        )?
        .l()?,
    );
    let length = env.get_array_length(&fields)?;
    if length != 3 {
        location.line = 76;
        let args = env.new_object_array(3, "java/lang/Object", JObject::null())?;
        let key = env.new_string(RAW_GENOTYPE_COUNT_KEY)?;
        let count = boxed(env, length)?;
        env.set_object_array_element(&args, 0, key)?;
        env.set_object_array_element(&args, 1, count)?;
        env.set_object_array_element(&args, 2, raw)?;
        let format =
            env.new_string("Raw value for %s has %d values, expected 3. Annotation value is %s")?;
        let msg = env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&format).into(), (&args).into()],
            )?
            .l()?;
        let err = env.new_object(BAD_INPUT, "(Ljava/lang/String;)V", &[(&msg).into()])?;
        env.throw(JThrowable::from(err))?;
        return Err(Error::JavaException);
    }
    let mut values = [0; 3];
    for (i, value) in values.iter_mut().enumerate() {
        location.line = 78 + i as i32;
        let field = env.get_object_array_element(&fields, i as i32)?;
        match env.call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[(&field).into()],
        ) {
            Ok(number) => *value = number.i()?,
            Err(Error::JavaException) => {
                let cause = env.exception_occurred()?;
                env.exception_clear()?;
                if !env.is_instance_of(&cause, "java/lang/NumberFormatException")? {
                    env.throw(cause)?;
                    return Err(Error::JavaException);
                }
                location.number_cause = location.line;
                location.line = 83;
                let prefix = env.new_string("malformed RAW_GT_COUNT annotation: ")?;
                let msg = env
                    .call_method(
                        prefix,
                        "concat",
                        "(Ljava/lang/String;)Ljava/lang/String;",
                        &[raw.into()],
                    )?
                    .l()?;
                let err = env.new_object(
                    BAD_INPUT,
                    "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                    &[(&msg).into(), (&cause).into()],
                )?;
                env.throw(JThrowable::from(err))?;
                return Err(Error::JavaException);
            }
            Err(err) => return Err(err),
        }
    }
    location.line = 81;
    types.count_list(env, values)
}

const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";

fn attribute<'j>(
    env: &mut JNIEnv<'j>,
    data: &JObject,
    allele: &JObject,
    base: bool,
    location: &mut Location,
) -> Result<JObject<'j>> {
    if base {
        return reducible::getAttribute(env, data, allele)
            .inspect_err(|_| location.data_site = Some(reducible::site("getAttribute", 56)));
    }
    env.call_method(
        data,
        "getAttribute",
        "(Lhtsjdk/variant/variantcontext/Allele;)Ljava/lang/Object;",
        &[allele.into()],
    )?
    .l()
}

fn integer(env: &mut JNIEnv, types: &RawGtTypes, list: &JObject, index: i32) -> Result<i32> {
    if list.is_null() {
        return null_error(env, "Cannot invoke \"java.util.List.get(int)\" because the return value of \"org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.ReducibleAnnotationData.getAttribute(htsjdk.variant.variantcontext.Allele)\" is null");
    }
    // One JVM access both checks the erased generic element and unboxes the original Integer.
    types.integer(env, list, index)
}

fn combineAttributeMap<'j>(
    env: &mut JNIEnv<'j>,
    previous: &JObject,
    data: &JObject,
    allele: &JObject,
    base: bool,
    types: &RawGtTypes,
    location: &mut Location,
) -> Result<JObject<'j>> {
    if previous.is_null() {
        // Keep the actual first List, including changes a later input may make to it.
        location.line = 93;
        let value = attribute(env, data, allele, base, location)?;
        return types.as_list(env, &value);
    }
    let result = env.new_object_array(3, "java/lang/Integer", JObject::null())?;
    for i in 0..3 {
        location.line = 89 + i;
        let left = integer(env, types, previous, i)?;
        // Each read calls getAttribute again in the original; overrides can return a new list.
        let next = attribute(env, data, allele, base, location)?;
        let value = left.wrapping_add(integer(env, types, &next, i)?);
        let boxed = boxed(env, value)?;
        env.set_object_array_element(&result, i, boxed)?;
    }
    crate::annotation_values::array_list(env, &result)
}

fn makeRawAnnotationString<'j>(env: &mut JNIEnv<'j>, counts: &JObject, types: Option<&RawGtTypes>) -> Result<JObject<'j>> {
    if counts.is_null() {
        return null_error(env, "Cannot invoke \"java.util.List.get(int)\" because the return value of \"java.util.Map.get(Object)\" is null");
    }
    let types = types.ok_or(Error::NullPtr("RawGtTypes for populated counts"))?;
    let prefix = env.new_string(".,")?;
    let text = env.new_object(
        "java/lang/StringBuilder",
        "(Ljava/lang/String;)V",
        &[(&prefix).into()],
    )?;
    for i in [1, 2] {
        if i == 2 {
            env.call_method(
                &text,
                "append",
                "(C)Ljava/lang/StringBuilder;",
                &[u16::from(b',').into()],
            )?;
        }
        let value = element(env, counts, i)?;
        types.append_value(env, &text, &value)?;
    }
    env.call_method(text, "toString", "()Ljava/lang/String;", &[])?
        .l()
}

fn reduce<'j>(
    env: &mut JNIEnv<'j>,
    annotation: &JObject,
    items: &JObject,
    location: &mut Location,
) -> Result<JObject<'j>> {
    let allele = env
        .get_static_field(ALLELE, "NO_CALL", "Lhtsjdk/variant/variantcontext/Allele;")?
        .l()?;
    location.line = 52;
    if items.is_null() {
        return null_error(
            env,
            "Cannot invoke \"java.util.List.iterator()\" because \"listOfRawData\" is null",
        );
    }
    let iterator = env
        .call_method(items, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    if iterator.is_null() {
        return null_error(env, "Cannot invoke \"java.util.Iterator.hasNext()\" because \"<local4>\" is null");
    }
    let data_class = env.find_class(reducible::CLASS)?;
    let mut combined = JObject::null();
    let has_next = |env: &mut JNIEnv| env.call_method(&iterator, "hasNext", "()Z", &[])?.z();
    let types = if has_next(env)? { Some(RawGtTypes::resolve(env)?) } else { None };
    if let Some(types) = &types {
      loop {
        let updated = env.with_local_frame_returning_local(48, |env| -> Result<_> {
            let item = types.next_data(env, &iterator)?;
            location.line=69;
            if item.is_null() {
                return null_error(env, "Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.ReducibleAnnotationData.getRawData()\" because \"myData\" is null");
            }
            let base=reducible::exact_class(env,&item,&data_class)?;
            let raw=if base {
                reducible::getRawData(env,&item).inspect_err(|_|location.data_site=Some(reducible::site("getRawData",29)))?
            } else {
                env.call_method(&item,"getRawData","()Ljava/lang/String;",&[])?.l()?
            };
            let values = parseRawDataString(env,&raw,types,location)?;
            location.line=69;
            if base {
                reducible::putAttribute(env,&item,&allele,&values).inspect_err(|_|location.data_site=Some(reducible::site("putAttribute",65)))?;
            } else {
                env.call_method(&item,"putAttribute","(Lhtsjdk/variant/variantcontext/Allele;Ljava/lang/Object;)V",&[(&allele).into(),(&values).into()])?;
            }
            location.line=88;
            combineAttributeMap(env,&combined,&item,&allele,base,types,location)
        })?;
        env.delete_local_ref(combined)?;
        combined = updated;
        location.line = 52;
        if !has_next(env)? { break; }
      }
    }
    location.line = 56;
    let map = env.new_object("java/util/HashMap", "()V", &[])?;
    location.line = 65;
    let value = makeRawAnnotationString(env, &combined, types.as_ref())?;
    location.line = 58;
    let key = env
        .call_method(annotation, "getPrimaryRawKey", "()Ljava/lang/String;", &[])?
        .l()?;
    env.call_method(
        &map,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&key).into(), (&value).into()],
    )?;
    Ok(map)
}

pub fn combineRawData<'j>(
    env: &mut JNIEnv<'j>,
    annotation: &JObject,
    items: &JObject,
) -> Result<JObject<'j>> {
    let mut location = Location {
        line: 50,
        number_cause: 0,
        data_site: None,
    };
    let outcome = reduce(env, annotation, items, &mut location);
    if matches!(outcome, Err(Error::JavaException)) {
        crate::annotation_trace::restore(
            env,
            RAW_CLASS,
            "combineRawData",
            "rawGtCombine",
            location.number_cause != 0,
            |cause| {
                let line = if cause {
                    location.number_cause
                } else {
                    location.line
                };
                let mut frames: Vec<_> = Location::frames(line)
                    .into_iter()
                    .map(|(method, line)| {
                        crate::java_stack_trace::Site::new(
                            RAW_CLASS,
                            method,
                            "RawGtCount.java",
                            line,
                        )
                    })
                    .collect();
                if let Some(inner) = location.data_site {
                    frames.insert(0, inner);
                }
                frames
            },
        );
    }
    outcome
}

/// Locations in the GATK 4.7.0.0 sources for exceptions leaving the ported reduction.
#[derive(Default)]
struct Location {
    line: i32,
    number_cause: i32,
    data_site: Option<crate::java_stack_trace::Site>,
}

impl Location {
    fn frames(line: i32) -> Vec<(&'static str, i32)> {
        match line {
            74..=83 => vec![
                ("parseRawDataString", line),
                ("parseRawDataString", 69),
                ("combineRawData", 53),
            ],
            69 => vec![("parseRawDataString", 69), ("combineRawData", 53)],
            88..=94 => vec![("combineAttributeMap", line), ("combineRawData", 54)],
            65 => vec![("makeRawAnnotationString", 65), ("combineRawData", 57)],
            _ => vec![("combineRawData", line)],
        }
    }
}
