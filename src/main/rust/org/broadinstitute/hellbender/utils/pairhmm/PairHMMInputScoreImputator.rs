//! Bind an HTSJDK record to a scoring policy without computing penalties.
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{objects::JObject, JNIEnv};

/// Resolve SAMRecord methods once for the traversal. Use a JNI local frame per read.
pub struct PairHMMReadAdapter(Methods);

pub struct PairHMMRead<'a, 'j>(pub(crate) ReadData<'a, 'j>);

impl PairHMMReadAdapter {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self(Methods::new(env)?))
    }
    pub fn read<'a, 'j>(
        &'a self,
        env: &'a mut JNIEnv<'j>,
        record: JObject<'j>,
    ) -> HtsResult<PairHMMRead<'a, 'j>> {
        if record.is_null() || !env.is_instance_of(&record, "htsjdk/samtools/SAMRecord")? {
            return Err(Failure(3, "Expected an HTSJDK SAMRecord".into()));
        }
        Ok(PairHMMRead(ReadData::new(env, &self.0, record)?))
    }
}

pub trait PairHMMInputScoreImputator {
    fn impute(&self, read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation;
}
