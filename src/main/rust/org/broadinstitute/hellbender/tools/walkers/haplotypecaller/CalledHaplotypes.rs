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

use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet as JdkSet,
};

// Even if all hashes collide, HashMap.put needs eight preexisting
// neighbours before requesting a tree bin. Keep larger sets on the JDK.
const MAX_LIST_KEYS: usize = 8;

#[derive(Clone, Copy)]
struct Key {
    index: usize,
    hash: i32,
}

impl JavaHash for Key {
    fn java_hash(&self) -> i32 {
        self.hash
    }
}
impl JavaEq for Key {
    fn java_equals(&self, other: &Self) -> bool {
        self.index == other.index && self.hash == other.hash
    }
}

enum Keys {
    Small(JdkSet<Key>),
    Java(GlobalRef),
}

pub struct CalledHaplotypeSet {
    keys: Keys,
    entries: Vec<SharedHaplotype>,
    byHash: HashMap<i32, Vec<usize>>,
}

impl CalledHaplotypeSet {
    pub fn new(_env: &mut JNIEnv) -> HtsResult<Self> {
        Ok(Self {
            keys: Keys::Small(JdkSet::new()),
            entries: Vec::new(),
            byHash: HashMap::new(),
        })
    }
    fn addJava(env: &mut JNIEnv, set: &JObject, entry: Key) -> HtsResult<()> {
        let token = crate::occurrence_matrix::key(env, entry.index, entry.hash)?;
        let token = env.auto_local(token);
        invoke!(env, set, "add", "(Ljava/lang/Object;)Z", &[(&*token).into()])?;
        Ok(())
    }
    // Replay the original insertion order, not the order of HashSet.iterator().
    // The stored hashes belong to insertion time. No haplotype is read again.
    fn javaSet(env: &mut JNIEnv, small: &JdkSet<Key>) -> HtsResult<GlobalRef> {
        let mut hashes = [0; MAX_LIST_KEYS];
        let keys = small.iter().expect("at most eight keys");
        let count = keys.len();
        for k in keys {
            hashes[k.index] = k.hash;
        }
        let set = env.new_object("java/util/HashSet", "()V", &[])?;
        let set = env.auto_local(set);
        for (index, &hash) in hashes[..count].iter().enumerate() {
            Self::addJava(env, &set, Key { index, hash })?;
        }
        Ok(env.new_global_ref(&*set)?)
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
        let entry = Key { index: self.entries.len(), hash };
        match &mut self.keys {
            Keys::Small(keys) if entry.index < MAX_LIST_KEYS => {
                keys.add(entry).expect("at most eight keys");
            }
            Keys::Small(keys) => {
                let set = Self::javaSet(env, keys)?;
                Self::addJava(env, set.as_obj(), entry)?;
                self.keys = Keys::Java(set);
            }
            Keys::Java(set) => Self::addJava(env, set.as_obj(), entry)?,
        }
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
        let extra = |env: &mut JNIEnv, h: &SharedHaplotype| -> HtsResult<Key> {
            let hap = h.borrow();
            let hash = hap.hashCode(env)?;
            let index = self.byHash.get(&hash).into_iter().flatten().copied()
                .find(|&i| hap.equals(&self.entries[i].borrow()))
                .unwrap_or(self.len());
            Ok(Key { index, hash })
        };
        let get = |i: usize| {
            self.entries.get(i).or(reference).cloned()
                .ok_or_else(|| crate::reference_types::Failure(3, "Missing BAM haplotype".into()))
        };
        let restored;
        let set = match &self.keys {
            Keys::Small(keys) if reference.is_none() || self.len() < MAX_LIST_KEYS => {
                let ordered = keys.iter().expect("at most eight keys");
                let mut copy = JdkSet::fromCollection(ordered.copied()).expect("at most eight keys");
                if let Some(h) = reference {
                    copy.add(extra(env, h)?).expect("at most eight keys");
                }
                return copy.iter().expect("at most eight keys").map(|k| get(k.index)).collect();
            }
            Keys::Small(keys) => {
                restored = Self::javaSet(env, keys)?;
                &restored
            }
            Keys::Java(set) => set,
        };
        env.with_local_frame(12, |env| {
            let copy = env.new_object(
                "java/util/HashSet",
                "(Ljava/util/Collection;)V",
                &[set.as_obj().into()],
            )?;
            if let Some(h) = reference {
                let k = extra(env, h)?;
                let token = key(env, k.index, k.hash)?;
                invoke!(env, &copy, "add", "(Ljava/lang/Object;)Z", &[(&token).into()])?;
            }
            indices(env, &copy)?.into_iter().map(get).collect()
        })
    }

    pub fn ordered(&self, env: &mut JNIEnv) -> HtsResult<Vec<SharedHaplotype>> {
        let set = match &self.keys {
            Keys::Small(keys) => {
                let entries = keys.iter().expect("at most eight keys");
                return Ok(entries.map(|k| self.entries[k.index].clone()).collect());
            }
            Keys::Java(set) => set,
        };
        let tokens = invoke!(
            env,
            set.as_obj(),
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
