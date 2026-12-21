//! Paired calls and the set of assembly haplotypes supporting those calls.
#![allow(non_snake_case)]
use crate::{
    assembly_result::SharedHaplotype,
    instance_method::invoke,
    kmer::invalid,
    reference_types::{text, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject, JObjectArray},
    JNIEnv,
};
use std::{cell::RefCell, collections::HashMap, rc::Rc};

/// Rust owns GATK haplotypes. The JDK owns HashSet bucket growth and traversal.
pub struct CalledHaplotypeSet {
    keys: GlobalRef,
    entries: Vec<SharedHaplotype>,
    byHash: HashMap<i32, Vec<usize>>,
}

impl CalledHaplotypeSet {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let keys = env.new_object("java/util/HashSet", "()V", &[])?;
        let keys = env.auto_local(keys);
        Ok(Self {
            keys: env.new_global_ref(&*keys)?,
            entries: Vec::new(),
            byHash: HashMap::new(),
        })
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
    pub fn len(&self) -> usize {
        self.entries.len()
    }
    pub fn contains(&self, haplotype: &crate::haplotype::Haplotype) -> bool {
        self.entries.iter().any(|h| haplotype.equals(&h.borrow()))
    }

    pub fn add(&mut self, env: &mut JNIEnv, haplotype: &SharedHaplotype) -> HtsResult<bool> {
        let h = haplotype.borrow();
        let hash = h.hashCode(env)?;
        if self.byHash.get(&hash).into_iter().flatten().any(|&i| {
            let other = &self.entries[i];
            Rc::ptr_eq(haplotype, other) || h.equals(&other.borrow())
        }) {
            return Ok(false);
        }
        let index = self.entries.len() as i32;
        // Map.Entry.hashCode is key ^ value. The two boxed integers give
        // each distinct haplotype an independent token with exactly its hash,
        // including when two different sequences have the same Arrays.hashCode.
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let mut boxed = |n: i32| {
                env.call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[n.into()],
                )?
                .l()
            };
            let key = boxed(index)?;
            let value = boxed(index ^ hash)?;
            let token = env.new_object(
                "java/util/AbstractMap$SimpleImmutableEntry",
                "(Ljava/lang/Object;Ljava/lang/Object;)V",
                &[(&key).into(), (&value).into()],
            )?;
            invoke!(
                env,
                self.keys.as_obj(),
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&token).into()]
            )?;
            Ok(())
        })?;
        self.byHash
            .entry(hash)
            .or_default()
            .push(self.entries.len());
        self.entries.push(haplotype.clone());
        Ok(true)
    }
    /// HaplotypeCallerEngine.callRegion copies the set before adding an
    /// optional reference. The new HashSet can have a different capacity and
    /// iteration order. Keep the original set unchanged for reference calls.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn orderedForBamOut(
        &self,
        env: &mut JNIEnv,
        reference: Option<&SharedHaplotype>,
    ) -> HtsResult<Vec<SharedHaplotype>> {
        use crate::occurrence_matrix::{indices, key};
        env.with_local_frame(12, |env| {
            let copy = env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[self.keys.as_obj().into()],
            )?;
            if let Some(h) = reference {
                let hap = h.borrow();
                let hash = hap.hashCode(env)?;
                let i = self.byHash.get(&hash).into_iter().flatten().copied()
                    .find(|&i| hap.equals(&self.entries[i].borrow()))
                    .unwrap_or(self.len());
                let token = key(env, i, hash)?;
                invoke!(env, &copy, "add", "(Ljava/lang/Object;)Z", &[(&token).into()])?;
            }
            indices(env, &copy)?.into_iter().map(|i| {
                self.entries.get(i).or(reference).cloned()
                    .ok_or_else(|| crate::reference_types::Failure(3, "Missing BAM haplotype".into()))
            }).collect()
        })
    }

    pub fn ordered(&self, env: &mut JNIEnv) -> HtsResult<Vec<SharedHaplotype>> {
        let tokens = invoke!(
            env,
            self.keys.as_obj(),
            "toArray",
            "()[Ljava/lang/Object;",
            &[]
        )?
        .l()?;
        let tokens = env.auto_local(JObjectArray::from(tokens));
        let mut result = Vec::with_capacity(self.len());
        for i in 0..self.len() {
            let token = env.get_object_array_element(&tokens, i as i32)?;
            let token = env.auto_local(token);
            let key = invoke!(env, &*token, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
            let key = env.auto_local(key);
            let index = invoke!(env, &*key, "intValue", "()I", &[])?.i()?;
            result.push(self.entries[index as usize].clone());
        }
        Ok(result)
    }
}

pub struct CalledHaplotypes {
    calls: GlobalRef,
    calledHaplotypes: Rc<RefCell<CalledHaplotypeSet>>,
}

impl CalledHaplotypes {
    pub fn new(
        env: &mut JNIEnv,
        calls: &JObject,
        calledHaplotypes: Rc<RefCell<CalledHaplotypeSet>>,
    ) -> HtsResult<Self> {
        if calls.is_null() {
            return Err(invalid("calls cannot be null"));
        }
        let callsEmpty = invoke!(env, calls, "isEmpty", "()Z", &[])?.z()?;
        let hapsEmpty = calledHaplotypes.borrow().is_empty();
        // The upstream validateArg message is evaluated even on the success path.
        let callText = env.with_local_frame(4, |env| text(env, calls, "toString"))?;
        let hapText = calledHaplotypes
            .borrow()
            .ordered(env)?
            .iter()
            .map(|h| h.borrow().toString(env))
            .collect::<HtsResult<Vec<_>>>()?;
        if callsEmpty != hapsEmpty {
            return Err(invalid(format!("Calls and calledHaplotypes should both be empty or both not but got calls={callText} calledHaplotypes=[{}]",hapText.join(", "))));
        }
        Ok(Self {
            calls: env.new_global_ref(calls)?,
            calledHaplotypes,
        })
    }
    pub fn getCalls(&self) -> &JObject<'static> {
        self.calls.as_obj()
    }
    pub fn getCalledHaplotypes(&self) -> &Rc<RefCell<CalledHaplotypeSet>> {
        &self.calledHaplotypes
    }
}
