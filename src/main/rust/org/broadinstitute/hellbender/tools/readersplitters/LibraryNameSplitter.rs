use super::read_group_splitter::ReadGroupSplitter;
pub(super) struct LibraryNameSplitter(jni::objects::JMethodID);
impl LibraryNameSplitter {
    pub(super) fn new(env: &mut jni::JNIEnv) -> crate::reference_types::HtsResult<Self> {
        Ok(Self(env.get_method_id(
            "htsjdk/samtools/SAMReadGroupRecord",
            "getLibrary",
            "()Ljava/lang/String;",
        )?))
    }
}
impl ReadGroupSplitter for LibraryNameSplitter {
    fn getSplitByFunction(&self) -> jni::objects::JMethodID {
        self.0
    }
}
