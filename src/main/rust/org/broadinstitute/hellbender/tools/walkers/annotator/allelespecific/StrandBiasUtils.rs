//! The two strand counts correspond to forward and reverse reads.
#![allow(non_snake_case)]
use jni::{
    errors::{Error, Result},
    JNIEnv,
};
pub(crate) fn combineAttributeMap(
    env: &mut JNIEnv,
    combined: &mut [Option<Vec<i32>>],
    sample: Vec<Option<Vec<i32>>>,
) -> Result<()> {
    for (slot, counts) in combined.iter_mut().zip(sample) {
        let Some(mut counts) = counts else { continue };
        if let Some(previous) = slot {
            for i in 0..2 {
                if i >= previous.len() || i >= counts.len() {
                    env.throw_new(
                        "java/lang/IndexOutOfBoundsException",
                        format!(
                            "Index {i} out of bounds for length {}",
                            previous.len().min(counts.len())
                        ),
                    )?;
                    return Err(Error::JavaException);
                }
                previous[i] = previous[i].wrapping_add(counts[i]);
            }
        } else {
            if counts.len() == 1 {
                env.throw_new(
                    "java/lang/IndexOutOfBoundsException",
                    "Index 1 out of bounds for length 1",
                )?;
                return Err(Error::JavaException);
            }
            counts.truncate(2);
            *slot = Some(counts);
        }
    }
    Ok(())
}
pub(crate) fn makeRawAnnotationString(combined: &[Option<Vec<i32>>]) -> String {
    let mut output = String::new();
    for item in combined {
        if !output.is_empty() {
            output.push('|')
        }
        for (index, value) in item.as_deref().unwrap_or(&[0, 0]).iter().enumerate() {
            if index > 0 {
                output.push(',');
            }
            output.push_str(&value.to_string());
        }
    }
    output
}
