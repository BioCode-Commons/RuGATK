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

impl<T> crate::covariate::Covariate<T> for QualityScoreCovariate {
    const CLASS_NAME: &'static str = stringify!(QualityScoreCovariate);
    type Value = i64;
    type Key = i32;
    type Formatted<'a> = String where Self: 'a;

    fn recordValues<R: crate::standard_covariate_list::StandardRead<T>>(
        &self,
        read: &mut R,
        recordIndelValues: bool,
        add: impl FnMut(i32, i32, i32, i32) -> Result<(), R::Error>,
    ) -> Result<(), R::Error> {
        fn quality<E: From<crate::per_read_covariate_matrix::MatrixError>>(data: &[u8], index: i32) -> Result<i8, E> {
            data.get(index as usize).map(|&v| v as i8).ok_or_else(|| {
                crate::per_read_covariate_matrix::MatrixError::IndexOutOfBounds {
                    index,
                    length: data.len(),
                }
                .into()
            })
        }
        let input = read.quality_inputs(recordIndelValues)?;
        let indels = input.indels.as_ref().map(|q| {
            move |i| {
                Ok((
                    quality::<R::Error>(&q.insertion, i)?,
                    quality::<R::Error>(&q.deletion, i)?,
                ))
            }
        });
        Self::recordValues(
            input.count,
            |i| quality::<R::Error>(&input.bases, i),
            indels,
            add,
        )
    }

    fn formatKey(&self, key: i32) -> Self::Formatted<'_> {
        Self::formatKey(key, |n| n.to_string())
    }
    fn keyFromValue(&self, value: &Self::Value) -> Self::Key {
        // Byte and string inputs have been parsed at the report boundary.
        *value as i32
    }
    fn maximumKeyValue(&self) -> i32 {
        Self::maximumKeyValue()
    }
}
