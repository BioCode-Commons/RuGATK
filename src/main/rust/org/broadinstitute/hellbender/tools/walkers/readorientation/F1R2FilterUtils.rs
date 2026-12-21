#![allow(non_snake_case)]
use crate::{
    f1r2_filter_constants::MIDDLE_INDEX,
    nucleotide::Nucleotide,
    reference_types::{Failure, HtsResult},
};
pub fn getMiddleBase(env: &mut JNIEnv, context: &str) -> HtsResult<Nucleotide> {
    env.with_local_frame(4, |env| {
        let input = env.new_string(context)?;
        let mid = MIDDLE_INDEX as i32;
        let base = JString::from(
            env.call_method(
                &input,
                "substring",
                "(II)Ljava/lang/String;",
                &[mid.into(), (mid + 1).into()],
            )?
            .l()?,
        );
        let value: String = env.get_string(&base)?.into();
        parseBase(&value)
    })
}

use crate::{
    f1r2_filter_constants::{getEmptyBins, BIN_NAME, FIELD_SEPARATOR},
    instance_method::invoke,
    read_orientation::ReadOrientation,
};
use jni::{
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};

pub(crate) fn parseBase(s: &str) -> HtsResult<Nucleotide> {
    Nucleotide::values().into_iter().find(|b|b.encodeAsString()==s).ok_or_else(||Failure(3,format!("java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.utils.Nucleotide.{s}")))
}
pub fn labelToTriplet(
    env: &mut JNIEnv,
    label: &str,
) -> HtsResult<(String, Nucleotide, ReadOrientation)> {
    env.with_local_frame(10, |env| {
        let input = env.new_string(label)?;
        let separator = env.new_string(FIELD_SEPARATOR)?;
        let parts = JObjectArray::from(env.call_method(&input, "split", "(Ljava/lang/String;)[Ljava/lang/String;", &[(&separator).into()])?.l()?);
        if env.get_array_length(&parts)? != 3 {
            return Err(Failure(3, format!("java.lang.IllegalStateException: Invalid label: {label}")));
        }
        let mut field = |i| -> HtsResult<String> {
            let s = JString::from(env.get_object_array_element(&parts, i)?);
            let value: String = env.get_string(&s)?.into();
            Ok(value)
        };
        let ctx = field(0)?;
        let alt = parseBase(&field(1)?)?;
        let orientation = match field(2)?.as_str() {
            "F1R2" => ReadOrientation::F1R2,
            "F2R1" => ReadOrientation::F2R1,
            name => return Err(Failure(3,format!("java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.tools.walkers.readorientation.ReadOrientation.{name}"))),
        };
        Ok((ctx, alt, orientation))
    })
}

pub fn tripletToLabel(
    env: &mut JNIEnv,
    ctx: &str,
    alt: Nucleotide,
    orientation: ReadOrientation,
) -> HtsResult<String> {
    env.with_local_frame(10, |env| {
        let separator = env.new_string(FIELD_SEPARATOR)?;
        let parts = env.new_object_array(3, "java/lang/CharSequence", JObject::null())?;
        let orientation = match orientation {
            ReadOrientation::F1R2 => "F1R2",
            ReadOrientation::F2R1 => "F2R1",
        };
        for (i, value) in [ctx, alt.encodeAsString(), orientation].iter().enumerate() {
            let s = env.new_string(*value)?;
            env.set_object_array_element(&parts, i as i32, s)?;
        }
        let joined = JString::from(
            env.call_static_method(
                "java/lang/String",
                "join",
                "(Ljava/lang/CharSequence;[Ljava/lang/CharSequence;)Ljava/lang/String;",
                &[(&separator).into(), (&parts).into()],
            )?
            .l()?,
        );
        let result: String = env.get_string(&joined)?.into();
        Ok(result)
    })
}
pub fn createAltHistogram<'j>(
    env: &mut JNIEnv<'j>,
    ctx: &str,
    alt: Nucleotide,
    orientation: ReadOrientation,
    depth: i32,
) -> HtsResult<JObject<'j>> {
    let label = tripletToLabel(env, ctx, alt, orientation)?;
    createRefHistogram(env, &label, depth)
}
pub fn createRefHistogram<'j>(
    env: &mut JNIEnv<'j>,
    ctx: &str,
    depth: i32,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(16, |env| {
        let label = env.new_string(ctx)?;
        let name = env.new_string(BIN_NAME)?;
        let histogram = env.new_object(
            "htsjdk/samtools/util/Histogram",
            "(Ljava/lang/String;Ljava/lang/String;)V",
            &[(&name).into(), (&label).into()],
        )?;
        let bins = getEmptyBins(env, depth)?;
        env.call_method(
            &histogram,
            "prefillBins",
            "([Ljava/lang/Comparable;)V",
            &[(&bins).into()],
        )?;
        Ok(histogram)
    })
}
pub(crate) fn bin(env: &mut JNIEnv, h: &JObject, key: &JObject) -> HtsResult<f64> {
    let entry = invoke!(
        env,
        h,
        "get",
        "(Ljava/lang/Comparable;)Lhtsjdk/samtools/util/Histogram$Bin;",
        &[key.into()]
    )?
    .l()?;
    let entry = env.auto_local(entry);
    if entry.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Histogram$Bin.getValue()\" because the return value of \"htsjdk.samtools.util.Histogram.get(java.lang.Comparable)\" is null".into()));
    }
    Ok(invoke!(env, &*entry, "getValue", "()D", &[])?.d()?)
}
/// Scope Integer.valueOf to the M-step JNI frame. Each read still invokes
/// valueOf, Histogram.get and Bin.getValue, including for an empty bin.
#[derive(Default)]
pub(crate) struct HistogramBins<'j> {
    integer: Option<(
        jni::objects::AutoLocal<'j, jni::objects::JClass<'j>>,
        jni::objects::JStaticMethodID,
    )>,
}

impl<'j> HistogramBins<'j> {
    pub(crate) fn binValue(
        &mut self,
        env: &mut JNIEnv<'j>,
        h: &JObject,
        depth: i32,
    ) -> HtsResult<f64> {
        let (class, method) = match &self.integer {
            Some(binding) => binding,
            None => {
                let integer = env.find_class("java/lang/Integer")?;
                let class = env.auto_local(integer);
                let method =
                    env.get_static_method_id(&*class, "valueOf", "(I)Ljava/lang/Integer;")?;
                self.integer.insert((class, method))
            }
        };
        // SAFETY: the ID above belongs to the retained Integer class and
        // the single int argument and object return match its descriptor.
        let key = unsafe {
            env.call_static_method_unchecked(
                &**class,
                *method,
                jni::signature::ReturnType::Object,
                &[jni::sys::jvalue { i: depth }],
            )?
        }
        .l()?;
        let key = env.auto_local(key);
        bin(env, h, &key)
    }
}
