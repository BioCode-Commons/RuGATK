//! IntelSmithWaterman and its hardware-support decision are provided by the released Intel GKL.
use super::{AlignmentError, AlignmentResult, SWNativeAlignerWrapper, SmithWatermanAlignment};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};
pub struct SmithWatermanIntelAligner {
    aligner_wrapper: SWNativeAlignerWrapper,
}
impl SmithWatermanIntelAligner {
    pub fn new(env: &mut JNIEnv) -> AlignmentResult<Self> {
        let binding =
            env.new_object("com/intel/gkl/smithwaterman/IntelSmithWaterman", "()V", &[])?;
        let aligner_wrapper = SWNativeAlignerWrapper::new(env, &binding)?;
        if !env
            .call_method(
                &binding,
                "load",
                "(Ljava/io/File;)Z",
                &[(&JObject::null()).into()],
            )?
            .z()?
        {
            return Err(AlignmentError::HardwareFeatureException);
        }
        Ok(Self { aligner_wrapper })
    }
    pub fn binding(&self) -> &JObject<'static> {
        self.aligner_wrapper.binding()
    }
    pub fn align<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        reference: &JByteArray,
        alternate: &JByteArray,
        parameters: &JObject,
        strategy: &JObject,
    ) -> AlignmentResult<SmithWatermanAlignment<'j>> {
        self.aligner_wrapper
            .align(env, reference, alternate, parameters, strategy)
    }
    pub fn close(&mut self, env: &mut JNIEnv) -> AlignmentResult<()> {
        self.aligner_wrapper.close(env)
    }
}
