//! Default 0.1-wide histogram used for raw allele-specific rank sums.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{allele_specific_annotation_data::decimal, allele_subsetting_utils::MappingError};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
use crate::compressed_data_list::CompressedDataList;

#[derive(Default, Clone)]
pub struct Histogram {
    dataList: CompressedDataList<i32>,
}
#[cfg(feature = "htsjdk-jni")]
fn invalid(message: &str) -> MappingError {
    MappingError::Java(format!(
        "org.broadinstitute.hellbender.exceptions.GATKException: {message}"
    ))
}
impl Histogram {
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn add(&mut self, env: &mut JNIEnv, d: f64, count: i32) -> Result<(), MappingError> {
        if count < 1 {
            return Err(invalid("Cannot add non-positive counts to Histogram."));
        }
        let scaled = (d + 0.01 * 0.1) / 0.1;
        let floor = env
            .call_static_method("java/lang/Math", "floor", "(D)D", &[scaled.into()])?
            .d()?;
        let key = env
            .call_static_method("java/lang/Math", "round", "(D)J", &[floor.into()])?
            .j()?;
        let Ok(key) = i32::try_from(key) else {
            let s = env
                .call_static_method(
                    "java/lang/Double",
                    "toString",
                    "(D)Ljava/lang/String;",
                    &[d.into()],
                )?
                .l()?;
            let s: String = env.get_string(&s.into())?.into();
            return Err(invalid(&format!(
                "Histogram values are suspiciously extreme.  Failed to add {s} to the Histogram."
            )));
        };
        self.dataList.add(key, count);
        Ok(())
    }
    /// GATK computes the midpoint in bin units before applying the bin size.
    pub fn median(&self) -> Option<f64> {
        let counts = self.dataList.getValueCounts();
        let n = counts.values().copied().fold(0_i32, i32::wrapping_add);
        let middle = n.wrapping_add(1) / 2;
        let mut total = 0_i32;
        let mut first = None;
        for (&key, &count) in counts {
            total = total.wrapping_add(count);
            let key = f64::from(key);
            if total > middle {
                return Some(first.map_or(key, |v: f64| (v + key) / 2.0) * 0.1);
            }
            if total == middle {
                if n % 2 != 0 {
                    return Some(key * 0.1);
                }
                first = Some(key);
            }
        }
        None
    }
    pub(crate) fn isEmpty(&self) -> bool {
        self.dataList.isEmpty()
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn toString(&self, env: &mut JNIEnv) -> jni::errors::Result<String> {
        if self.isEmpty() {
            return Ok("NaN".to_string());
        }
        let counts = self.dataList.getValueCounts();
        let mut bins = Vec::with_capacity(counts.len());
        for (key, count) in counts {
            let value = decimal(env, "%.1f", f64::from(*key) * 0.1)?;
            bins.push(format!("{value},{count}"));
        }
        Ok(bins.join(","))
    }
}

#[cfg(feature = "native-genotypes")]
impl Histogram {
    pub(crate) fn addValue(&mut self, d: f64, count: i32) -> crate::failure::HtsResult<()> {
        let invalid = |message: &str| crate::failure::Failure(3, format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: {message}"
        ));
        if count < 1 {
            return Err(invalid("Cannot add non-positive counts to Histogram."));
        }
        // The upstream Math.round is applied after floor, so the value
        // is integral. Java narrows the long only if the bin key fits.
        let bin = ((d + 0.01 * 0.1) / 0.1).floor() as i64;
        let key = i32::try_from(bin).map_err(|_| invalid(&format!(
            "Histogram values are suspiciously extreme.  Failed to add {} to the Histogram.",
            rupicard_jdk::java::lang::double::toString(d)
        )))?;
        self.dataList.add(key, count);
        Ok(())
    }

    pub(crate) fn encode(&self, out: &mut String) {
        for (i, (bin, count)) in self.dataList.getValueCounts().iter().enumerate() {
            if i != 0 {
                out.push(',');
            }
            out.push_str(&crate::annotation_utils_native::formatDecimals::<1>(f64::from(*bin) * 0.1));
            out.push(',');
            out.push_str(&count.to_string());
        }
    }
}
