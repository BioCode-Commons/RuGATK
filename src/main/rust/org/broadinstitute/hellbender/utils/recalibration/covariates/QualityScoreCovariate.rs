//! BQSR base, insertion, and deletion quality keys from GATK QualityScoreCovariate.
#![allow(non_snake_case)]

pub struct QualityScoreCovariate;

impl QualityScoreCovariate {
    /// The caller reads BI and BD with the original ReadUtils only when indel keys are requested.
    pub fn recordValues<E>(
        baseQualityCount: i32,
        mut baseQuality: impl FnMut(i32) -> Result<i8, E>,
        mut indelQualities: Option<impl FnMut(i32) -> Result<(i8, i8), E>>,
        mut addCovariate: impl FnMut(i32, i32, i32, i32) -> Result<(), E>,
    ) -> Result<(), E> {
        for i in 0..baseQualityCount {
            let q = baseQuality(i)?;
            let (ins, del) = match &mut indelQualities {
                Some(get) => get(i)?,
                None => (0, 0),
            };
            addCovariate(i32::from(q), i32::from(ins), i32::from(del), i)?;
        }
        Ok(())
    }

    pub fn formatKey<T>(key: i32, format_decimal: impl FnOnce(i32) -> T) -> T {
        format_decimal(key)
    }
    pub fn keyFromValue<S, E>(
        value: QualityValue<S>,
        parse_byte: impl FnOnce(S) -> Result<i8, E>,
    ) -> Result<i32, E> {
        Ok(match value {
            QualityValue::String(s) => i32::from(parse_byte(s)?),
            QualityValue::Long(v) => v as i32,
            QualityValue::Byte(v) => i32::from(v),
        })
    }
    /// QualityUtils.MAX_SAM_QUAL_SCORE is the pinned HTSJDK SAMUtils.MAX_PHRED_SCORE.
    pub fn maximumKeyValue() -> i32 {
        93
    }
}

pub enum QualityValue<S> {
    String(S),
    Long(i64),
    Byte(i8),
}
