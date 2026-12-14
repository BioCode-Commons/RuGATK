//! Required read input specifiers with the original unmodifiable list view.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::{
    command_line_program::{Argument, Cardinality},
    read_input_argument_collection::{ReadInputArgumentCollection, ReadInputArguments},
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
pub(crate) const readFilesNames: Argument = Argument {
    name: "input",
    short: "I",
    kind: "GATKPath",
    cardinality: Cardinality::ManyRequired,
    doc: "BAM/SAM/CRAM file containing reads",
};
pub struct RequiredReadInputArgumentCollection {
    pub readFilesNames: Option<GlobalRef>,
    pub common: ReadInputArguments,
}
impl ReadInputArgumentCollection for RequiredReadInputArgumentCollection {
    fn arguments(&self) -> &ReadInputArguments {
        &self.common
    }
    fn getReadPathSpecifiers<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let null = JObject::null();
        let source = self
            .readFilesNames
            .as_ref()
            .map_or(&null, GlobalRef::as_obj);
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "unmodifiableList",
                "(Ljava/util/List;)Ljava/util/List;",
                &[source.into()],
            )?
            .l()?)
    }
}

impl RequiredReadInputArgumentCollection {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            readFilesNames: None,
            common: ReadInputArguments::new(env)?,
        })
    }
    pub fn set_read_files(
        &mut self,
        env: &mut JNIEnv,
        raw: &[String],
        tags: &[Option<String>],
    ) -> HtsResult<()> {
        self.readFilesNames = Some(
            crate::read_input_argument_collection::collectPathSpecifiers(
                env,
                readFilesNames.name,
                raw,
                tags,
            )?,
        );
        Ok(())
    }
}
