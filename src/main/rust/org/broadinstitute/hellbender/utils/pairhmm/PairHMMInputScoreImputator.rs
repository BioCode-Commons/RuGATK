//! Bind an HTSJDK record to a scoring policy without computing penalties.
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{objects::{GlobalRef, JClass, JObject}, JNIEnv};

/// Resolve SAMRecord methods once for the traversal. Use a JNI local frame per read.
pub struct PairHMMReadAdapter {
    methods: Methods,
    sam: GlobalRef,
    bam: std::cell::OnceCell<GlobalRef>,
}

pub struct PairHMMRead<'a, 'j>(pub(crate) ReadData<'a, 'j>);

impl PairHMMReadAdapter {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let methods = Methods::new(env)?;
        let class = env.find_class("htsjdk/samtools/SAMRecord")?;
        let class = env.auto_local(class);
        Ok(Self {
            methods,
            sam: env.new_global_ref(&*class)?,
            bam: std::cell::OnceCell::new(),
        })
    }
    pub fn read<'a, 'j>(
        &'a self,
        env: &'a mut JNIEnv<'j>,
        record: JObject<'j>,
    ) -> HtsResult<PairHMMRead<'a, 'j>> {
        let sam: &JClass = self.sam.as_obj().into();
        if record.is_null() || !env.is_instance_of(&record, sam)? {
            return Err(Failure(3, "Expected an HTSJDK SAMRecord".into()));
        }
        Ok(PairHMMRead(ReadData::new(env, &self.methods, record)?))
    }

    pub(crate) fn is_concrete_record(&self, read: &mut ReadData<'_, '_>) -> HtsResult<bool> {
        let class = read.env.get_object_class(&read.obj)?;
        if read.env.is_same_object(&class, self.sam.as_obj())? {
            return Ok(true);
        }
        if self.bam.get().is_none() {
            let bam = read.env.find_class("htsjdk/samtools/BAMRecord")?;
            let _ = self.bam.set(read.env.new_global_ref(&bam)?);
        }
        let bam = self.bam.get().expect("BAMRecord class");
        Ok(read.env.is_same_object(&class, bam.as_obj())?)
    }
}

pub trait PairHMMInputScoreImputator {
    fn impute(&self, read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation;
}
