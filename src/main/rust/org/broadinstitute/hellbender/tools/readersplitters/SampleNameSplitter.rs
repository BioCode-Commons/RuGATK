use super::read_group_splitter::ReadGroupSplitter;
pub(super) struct SampleNameSplitter(jni::objects::JMethodID);
impl SampleNameSplitter {
    pub(super) fn new(env: &mut jni::JNIEnv) -> crate::reference_types::HtsResult<Self> {
        Ok(Self(env.get_method_id(
            "htsjdk/samtools/SAMReadGroupRecord",
            "getSample",
            "()Ljava/lang/String;",
        )?))
    }
}
impl ReadGroupSplitter for SampleNameSplitter {
    fn getSplitByFunction(&self) -> jni::objects::JMethodID {
        self.0
    }
}
