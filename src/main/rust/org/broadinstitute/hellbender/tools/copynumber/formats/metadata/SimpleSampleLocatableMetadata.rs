//! Sample identity paired with the original SAM sequence dictionary.
#![allow(non_snake_case)]
use crate::copy_number_argument_validation_utils::illegalArgument;
use crate::{reference_types::HtsResult, sample_locatable_metadata::SampleLocatableMetadata};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

#[derive(Clone)]
pub struct SimpleSampleLocatableMetadata {
    sampleName: String,
    dictionary: GlobalRef,
}
impl SimpleSampleLocatableMetadata {
    pub fn new(env: &JNIEnv, sampleName: Option<&str>, dictionary: &JObject) -> HtsResult<Self> {
        let name = sampleName.ok_or_else(|| {
            illegalArgument("The string is null: string must not be null or empty")
        })?;
        if name.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty",
            ));
        }
        if dictionary.is_null() {
            return Err(illegalArgument("Null object is not allowed here."));
        }
        Ok(Self {
            sampleName: name.to_owned(),
            dictionary: env.new_global_ref(dictionary)?,
        })
    }
}
impl SampleLocatableMetadata for SimpleSampleLocatableMetadata {
    fn getSampleName(&self) -> &str {
        &self.sampleName
    }
    fn getSequenceDictionary(&self) -> &JObject<'_> {
        self.dictionary.as_obj()
    }
}

impl SimpleSampleLocatableMetadata {
    pub fn toHeader<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(8, |env| {
            let group = env.new_string("GATKCopyNumber")?;
            let rg = env.new_object(
                "htsjdk/samtools/SAMReadGroupRecord",
                "(Ljava/lang/String;)V",
                &[(&group).into()],
            )?;
            let tag = env.new_string("SM")?;
            let sample = env.new_string(self.getSampleName())?;
            env.call_method(
                &rg,
                "setAttribute",
                "(Ljava/lang/String;Ljava/lang/String;)V",
                &[(&tag).into(), (&sample).into()],
            )?;
            let header = env.new_object("htsjdk/samtools/SAMFileHeader", "()V", &[])?;
            env.call_method(
                &header,
                "addReadGroup",
                "(Lhtsjdk/samtools/SAMReadGroupRecord;)V",
                &[(&rg).into()],
            )?;
            env.call_method(
                &header,
                "setSequenceDictionary",
                "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
                &[self.getSequenceDictionary().into()],
            )?;
            Ok(header)
        })
    }
}
