//! Optional reference specifier parsed from the reference argument.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{Argument, Cardinality},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

#[allow(non_upper_case_globals)]
pub(crate) const referenceInputPathSpecifier: Argument = Argument {
    name: "reference",
    short: "R",
    kind: "GATKPath",
    cardinality: Cardinality::Optional,
    doc: "Reference sequence",
};

#[derive(Default)]
pub struct OptionalReferenceInputArgumentCollection {
    referenceInputPathSpecifier: Option<GlobalRef>,
}

impl OptionalReferenceInputArgumentCollection {
    pub fn new(env: &mut JNIEnv, raw: Option<&str>) -> HtsResult<Self> {
        Self::with_tag(env, raw, None)
    }
    pub fn with_tag(env: &mut JNIEnv, raw: Option<&str>, tag: Option<&str>) -> HtsResult<Self> {
        let reference = raw
            .map(|value| {
                let path=crate::gatk_path::parse(env,referenceInputPathSpecifier.name,value,tag)?;
                Ok::<_, crate::reference_types::Failure>(env.new_global_ref(path)?)
            })
            .transpose()?;
        Ok(Self {
            referenceInputPathSpecifier: reference,
        })
    }
}
impl ReferenceInputArgumentCollection for OptionalReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&JObject<'static>> {
        self.referenceInputPathSpecifier
            .as_ref()
            .map(GlobalRef::as_obj)
    }
}
