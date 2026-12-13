//! AbstractBCICodec.makeIndexableSourceFromStream(InputStream), the only
//! BCI decoder method reached by IndexFeatureFile after feature discovery.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::objects::JObject;

pub(crate) fn makeIndexableSourceFromStream<'j>(_stream: &JObject) -> HtsResult<JObject<'j>> {
    Err(Failure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: unimplemented method".to_owned(),
    ))
}
