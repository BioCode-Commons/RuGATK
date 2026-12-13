//! Thread-local dictionary lookups used by GenomeLocParser in GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::reference_types::{text, Failure, HtsResult};
use jni::{
    objects::{GlobalRef, JMethodID, JObject, JString, JValue},
    signature::{Primitive, ReturnType},
    JNIEnv,
};

#[derive(Clone, Copy)]
pub enum SequenceKey<'a, 'j> {
    Contig(&'a JString<'j>),
    Index(i32),
}

pub struct MRUCachingSAMSequenceDictionary<'a, 'j> {
    dict: &'a JObject<'j>,
    lastSSR: Option<GlobalRef>,
    lastContig: GlobalRef,
    lastIndex: i32,
    string_equals: JMethodID,
}

impl<'a, 'j> MRUCachingSAMSequenceDictionary<'a, 'j> {
    pub fn new(env: &mut JNIEnv, dict: &'a JObject<'j>) -> HtsResult<Self> {
        if dict.is_null() {
            return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.isEmpty()\" because \"dict\" is null".into()));
        }
        if env.call_method(dict, "isEmpty", "()Z", &[])?.z()? {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Dictionary cannot have size zero".into(),
            ));
        }
        let empty = env.new_string("")?;
        Ok(Self {
            dict,
            lastSSR: None,
            lastContig: env.new_global_ref(empty)?,
            lastIndex: -1,
            string_equals: env.get_method_id(
                "java/lang/String",
                "equals",
                "(Ljava/lang/Object;)Z",
            )?,
        })
    }

    pub fn getDictionary(&self) -> &JObject<'j> {
        self.dict
    }

    pub fn hasContig(&self, env: &mut JNIEnv, contig: &JString) -> HtsResult<bool> {
        if self.isCached(env, SequenceKey::Contig(contig))? {
            return Ok(true);
        }
        let record = env
            .call_method(
                self.dict,
                "getSequence",
                "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                &[contig.into()],
            )?
            .l()?;
        let present = !record.is_null();
        env.delete_local_ref(record)?;
        Ok(present)
    }

    pub fn getSequence(
        &mut self,
        env: &mut JNIEnv,
        key: SequenceKey,
    ) -> HtsResult<Option<&JObject<'static>>> {
        if !self.isCached(env, key)? {
            self.updateCache(env, key)?;
        }
        Ok(self.lastSSR.as_ref().map(GlobalRef::as_obj))
    }

    pub fn getSequenceIndex(&mut self, env: &mut JNIEnv, contig: &JString) -> HtsResult<i32> {
        if !self.isCached(env, SequenceKey::Contig(contig))? {
            self.updateCache(env, SequenceKey::Contig(contig))?;
        }
        Ok(self.lastIndex)
    }

    pub fn isCached(&self, env: &mut JNIEnv, key: SequenceKey) -> HtsResult<bool> {
        match key {
            SequenceKey::Index(index) => Ok(index == self.lastIndex),
            SequenceKey::Contig(contig) => {
                if contig.is_null() {
                    return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"contig\" is null".into()));
                }
                // The ID belongs to String.equals(Object) and the cached name comes from the dictionary.
                Ok(unsafe {
                    env.call_method_unchecked(
                        contig,
                        self.string_equals,
                        ReturnType::Primitive(Primitive::Boolean),
                        &[JValue::Object(self.lastContig.as_obj()).as_jni()],
                    )
                }?
                .z()?)
            }
        }
    }

    fn updateCache(&mut self, env: &mut JNIEnv, key: SequenceKey) -> HtsResult<()> {
        let record = match key {
            SequenceKey::Contig(name) => env
                .call_method(
                    self.dict,
                    "getSequence",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[name.into()],
                )?
                .l()?,
            SequenceKey::Index(index) => env
                .call_method(
                    self.dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[index.into()],
                )?
                .l()?,
        };
        if record.is_null() {
            let (name, index) = match key {
                SequenceKey::Contig(name) => (text(env, name, "toString")?, -1),
                SequenceKey::Index(i) => ("null".to_owned(), i),
            };
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: BUG: requested unknown contig={name} index={index}")));
        }
        self.lastSSR = Some(env.new_global_ref(&record)?);
        let name = env
            .call_method(&record, "getSequenceName", "()Ljava/lang/String;", &[])?
            .l()?;
        self.lastContig = env.new_global_ref(&name)?;
        self.lastIndex = env
            .call_method(&record, "getSequenceIndex", "()I", &[])?
            .i()?;
        env.delete_local_ref(name)?;
        env.delete_local_ref(record)?;
        Ok(())
    }
    pub(crate) fn cached_record(&self) -> Option<(&JObject<'static>, i32)> {
        self.lastSSR.as_ref().map(|record| (record.as_obj(), self.lastIndex))
    }
}
