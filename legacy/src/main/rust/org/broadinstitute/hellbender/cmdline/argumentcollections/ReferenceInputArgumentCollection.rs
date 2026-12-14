//! Reference input getters shared by the optional and required argument collections.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

pub trait ReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&JObject<'static>>;

    fn getReferenceFileName<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<Option<JString<'j>>> {
        let Some(specifier) = self.getReferenceSpecifier() else {
            return Ok(None);
        };
        let uri = env
            .call_method(specifier, "getURI", "()Ljava/net/URI;", &[])?
            .l()?;
        let name = env
            .call_method(uri, "getPath", "()Ljava/lang/String;", &[])?
            .l()?;
        Ok((!name.is_null()).then(|| JString::from(name)))
    }

    fn getReferencePath<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<Option<JObject<'j>>> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        self.getReferenceSpecifier().map(|path| crate::gatk_path::toPath(env, path).at(env, Site::new(
            "org.broadinstitute.hellbender.cmdline.argumentcollections.ReferenceInputArgumentCollection",
            "getReferencePath", "ReferenceInputArgumentCollection.java", 36
        ))).transpose()
    }
}
