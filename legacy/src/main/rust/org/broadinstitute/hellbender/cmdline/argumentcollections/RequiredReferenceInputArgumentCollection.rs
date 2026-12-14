//! Required reference sequence and its GATKPath specifier.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::{command_line_program::{Argument,Cardinality},reference_input_argument_collection::ReferenceInputArgumentCollection,reference_types::HtsResult};
use jni::{objects::{GlobalRef,JObject},JNIEnv};

pub(crate) const referenceInputPathSpecifier:Argument=Argument{name:"reference",short:"R",kind:"GATKPath",cardinality:Cardinality::Required,doc:"Reference sequence file"};

#[derive(Default)]
pub struct RequiredReferenceInputArgumentCollection{referenceInputPathSpecifier:Option<GlobalRef>}
impl RequiredReferenceInputArgumentCollection{
    pub fn new(env:&mut JNIEnv,raw:Option<&str>,tag:Option<&str>)->HtsResult<Self>{
        let input=raw.map(|value|->HtsResult<GlobalRef>{
            let path=crate::gatk_path::parse(env,referenceInputPathSpecifier.name,value,tag)?;
            Ok(env.new_global_ref(path)?)
        }).transpose()?;
        Ok(Self{referenceInputPathSpecifier:input})
    }
}
impl ReferenceInputArgumentCollection for RequiredReferenceInputArgumentCollection{
    fn getReferenceSpecifier(&self)->Option<&JObject<'static>>{self.referenceInputPathSpecifier.as_ref().map(GlobalRef::as_obj)}
}
