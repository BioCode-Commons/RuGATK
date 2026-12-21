//! Canonical platform names in the original PL matching order.
#![allow(non_snake_case, non_camel_case_types)]

use crate::{
    reference_types::{Failure, HtsResult},
    sequencer_flow_class::SequencerFlowClass,
};
use jni::{objects::JObject, JNIEnv};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NGSPlatform {
    ILLUMINA,
    SOLID,
    LS454,
    COMPLETE_GENOMICS,
    PACBIO,
    ION_TORRENT,
    CAPILLARY,
    HELICOS,
    ULTIMA,
    UNKNOWN,
}

impl NGSPlatform {
    pub const fn values() -> [Self; 10] {
        use NGSPlatform::*;
        [
            ILLUMINA,
            SOLID,
            LS454,
            COMPLETE_GENOMICS,
            PACBIO,
            ION_TORRENT,
            CAPILLARY,
            HELICOS,
            ULTIMA,
            UNKNOWN,
        ]
    }

    // The enum literals are already upper case in every locale.
    fn BAM_PL_NAMES(self) -> &'static [&'static str] {
        match self {
            Self::ILLUMINA => &["ILLUMINA", "SLX", "SOLEXA"],
            Self::SOLID => &["SOLID"],
            Self::LS454 => &["454", "LS454"],
            Self::COMPLETE_GENOMICS => &["COMPLETE"],
            Self::PACBIO => &["PACBIO"],
            Self::ION_TORRENT => &["IONTORRENT"],
            Self::CAPILLARY => &["CAPILLARY"],
            Self::HELICOS => &["HELICOS"],
            Self::ULTIMA => &["ULTIMA"],
            Self::UNKNOWN => &["UNKNOWN"],
        }
    }

    pub fn getDefaultPlatform<'j>(self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Ok(env.new_string(self.BAM_PL_NAMES()[0])?.into())
    }

    pub fn getSequencerType(self) -> SequencerFlowClass {
        match self {
            Self::ILLUMINA | Self::SOLID | Self::COMPLETE_GENOMICS | Self::PACBIO => {
                SequencerFlowClass::DISCRETE
            }
            Self::LS454 | Self::ION_TORRENT | Self::ULTIMA => SequencerFlowClass::FLOW,
            Self::CAPILLARY | Self::HELICOS | Self::UNKNOWN => SequencerFlowClass::OTHER,
        }
    }

    /// The SAMRecord backing the read and the caller-supplied SAMFileHeader.
    pub fn fromRead(env: &mut JNIEnv, read: &JObject, header: &JObject) -> HtsResult<Self> {
        if read.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: read cannot be null".into(),
            ));
        }
        env.with_local_frame(8, |env| {
            let platform = crate::read_utils::getPlatform(env, read, header)?;
            Self::fromReadGroupPL(env, &platform)
        })
    }

    pub fn fromReadGroupPL(env: &mut JNIEnv, plFromRG: &JObject) -> HtsResult<Self> {
        if plFromRG.is_null() {
            return Ok(Self::UNKNOWN);
        }
        env.with_local_frame(16, |env| {
            // No Locale.ROOT here: the Java method uses the default locale.
            let pl = env
                .call_method(plFromRG, "toUpperCase", "()Ljava/lang/String;", &[])?
                .l()?;
            for platform in Self::values() {
                for name in platform.BAM_PL_NAMES() {
                    let needle = env.new_string(*name)?;
                    if env
                        .call_method(
                            &pl,
                            "contains",
                            "(Ljava/lang/CharSequence;)Z",
                            &[(&needle).into()],
                        )?
                        .z()?
                    {
                        return Ok(platform);
                    }
                }
            }
            Ok(Self::UNKNOWN)
        })
    }

    pub fn isKnown(env: &mut JNIEnv, platform: &JObject) -> HtsResult<bool> {
        Ok(Self::fromReadGroupPL(env, platform)? != Self::UNKNOWN)
    }

    pub fn knownPlatformsString<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(16, |env| {
            let names = env.new_object("java/util/LinkedList", "()V", &[])?;
            for platform in Self::values() {
                for name in platform.BAM_PL_NAMES() {
                    let item = env.new_string(*name)?;
                    env.call_method(&names, "add", "(Ljava/lang/Object;)Z", &[(&item).into()])?;
                }
            }
            let comma = env.new_string(",")?;
            Ok(env
                .call_static_method(
                    "java/lang/String",
                    "join",
                    "(Ljava/lang/CharSequence;Ljava/lang/Iterable;)Ljava/lang/String;",
                    &[(&comma).into(), (&names).into()],
                )?
                .l()?)
        })
    }
}
