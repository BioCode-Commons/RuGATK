#![allow(non_snake_case)]
use crate::{
    base_utils::convertIUPACtoN,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray},
    JNIEnv,
};

#[derive(Default)]
pub struct IUPACReadTransformer {
    strictMode: bool,
    warned: bool,
}
impl IUPACReadTransformer {
    pub fn new(strictMode: bool) -> Self {
        Self {
            strictMode,
            warned: false,
        }
    }
    pub fn apply(&mut self, env: &mut JNIEnv, read: GlobalRef) -> HtsResult<GlobalRef> {
        env.with_local_frame(8,|env|->HtsResult<()>{
            let raw=JByteArray::from(invoke!(env,read.as_obj(),"getReadBases","()[B",&[])?.l()?);
            let mut bases=env.convert_byte_array(raw)?;
            if bases.iter().all(|b|matches!(b,b'A'|b'C'|b'T'|b'G'|b'N')){return Ok(());}
            let old=bases.clone();
            convertIUPACtoN(&mut bases,self.strictMode,false).map_err(|msg|Failure(2,msg))?;
            if old!=bases{
                if !self.warned{
                    let name=crate::reference_types::text(env,read.as_obj(),"getReadName")?;
                    let invalid=old.iter().copied().filter(|b|!matches!(b.to_ascii_uppercase(),b'A'|b'C'|b'T'|b'G'|b'N')).map(|b|char::from(b).to_string()).collect::<Vec<_>>().join(", ");
                    crate::logging_utils::log(env,"org.broadinstitute.hellbender.transformers.IUPACReadTransformer","warn",&format!("At least one read contains IUPAC bases that have been transformed.  Read {name} contains: [{invalid}]"))?;
                    self.warned=true;
                }
                let updated=env.byte_array_from_slice(&bases)?;
                invoke!(env,read.as_obj(),"setReadBases","([B)V",&[(&updated).into()])?;
            }
            Ok(())
        })?;
        Ok(read)
    }
}
