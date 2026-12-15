use super::read_group_splitter::ReadGroupSplitter;
pub(super) struct ReadGroupIdSplitter(jni::objects::JMethodID);
impl ReadGroupIdSplitter {
    pub(super) fn new(env: &mut jni::JNIEnv) -> crate::reference_types::HtsResult<Self> {
        Ok(Self(env.get_method_id(
            "htsjdk/samtools/SAMReadGroupRecord",
            "getId",
            "()Ljava/lang/String;",
        )?))
    }
}
impl ReadGroupSplitter for ReadGroupIdSplitter {
    fn getSplitByFunction(&self) -> jni::objects::JMethodID {
        self.0
    }
}
