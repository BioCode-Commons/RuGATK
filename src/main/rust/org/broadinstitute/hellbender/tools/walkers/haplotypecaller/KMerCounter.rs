//! Count equal windows without losing the backing offset of the first occurrence.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    kmer::{invalid, Kmer},
    occurrence_matrix,
    reference_types::HtsResult,
};
use jni::{objects::GlobalRef, JNIEnv};
use std::collections::HashMap;

pub struct CountedKmer {
    kmer: Kmer,
    count: i32,
}
impl CountedKmer {
    pub fn getKmer(&self) -> &Kmer {
        &self.kmer
    }
    pub fn getCount(&self) -> i32 {
        self.count
    }
    pub fn compareTo(&self, other: &Self) -> i32 {
        other.count.cmp(&self.count) as i32
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        let text = self.kmer.toString(env)?;
        let text = env.auto_local(text);
        let s: String = env.get_string(&text)?.into();
        Ok(format!("CountedKmer{{kmer='{s}', count={}}}", self.count))
    }
}

pub(crate) fn newMap(env: &mut JNIEnv) -> HtsResult<GlobalRef> {
    let map = env.new_object("java/util/HashMap", "()V", &[])?;
    let map = env.auto_local(map);
    Ok(env.new_global_ref(&*map)?)
}

// SimpleImmutableEntry(index, index ^ hash) has the Kmer hash and is
// non-Comparable. Canonical indices resolve equal windows even on collisions.
pub(crate) fn put(
    env: &mut JNIEnv,
    map: &GlobalRef,
    i: usize,
    hash: i32,
    value: Option<usize>,
) -> HtsResult<()> {
    env.with_local_frame(12, |env| -> HtsResult<()> {
        let key = occurrence_matrix::key(env, i, hash)?;
        let item = match value {
            Some(v) => env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[(v as i32).into()],
                )?
                .l()?,
            None => jni::objects::JObject::null(),
        };
        invoke!(
            env,
            map.as_obj(),
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&key).into(), (&item).into()]
        )?;
        Ok(())
    })
}

pub struct KMerCounter {
    countsByKMer: GlobalRef,
    kmerLength: i32,
    // This index is only queried by equality. All traversal uses the JDK map.
    index: HashMap<Kmer, usize>,
    counts: Vec<CountedKmer>,
}
impl KMerCounter {
    pub fn new(env: &mut JNIEnv, kmerLength: i32) -> HtsResult<Self> {
        if kmerLength <= 0 {
            return Err(invalid(format!(
                "kmerLength must be > 0 but got {kmerLength}"
            )));
        }
        Ok(Self {
            countsByKMer: newMap(env)?,
            kmerLength,
            index: HashMap::new(),
            counts: Vec::new(),
        })
    }
    pub(crate) fn position(&self, kmer: &Kmer) -> Option<usize> {
        self.index.get(kmer).copied()
    }
    pub fn getKmerCount(&self, kmer: &Kmer) -> i32 {
        self.position(kmer).map_or(0, |i| self.counts[i].count)
    }
    pub fn getCountedKmers(&self, env: &mut JNIEnv) -> HtsResult<Vec<&CountedKmer>> {
        let set = invoke!(
            env,
            self.countsByKMer.as_obj(),
            "keySet",
            "()Ljava/util/Set;",
            &[]
        )?
        .l()?;
        let set = env.auto_local(set);
        Ok(occurrence_matrix::indices(env, &set)?
            .into_iter()
            .map(|i| &self.counts[i])
            .collect())
    }
    pub fn getKmersWithCountsAtLeast(
        &self,
        env: &mut JNIEnv,
        minCount: i32,
    ) -> HtsResult<Vec<&Kmer>> {
        Ok(self
            .getCountedKmers(env)?
            .into_iter()
            .filter(|c| c.count >= minCount)
            .map(CountedKmer::getKmer)
            .collect())
    }
    pub fn clear(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        invoke!(env, self.countsByKMer.as_obj(), "clear", "()V", &[])?;
        self.index.clear();
        self.counts.clear();
        Ok(())
    }
    pub fn addKmer(&mut self, env: &mut JNIEnv, kmer: Kmer, kmerCount: i32) -> HtsResult<()> {
        if kmer.length() != self.kmerLength {
            let text = kmer.toString(env)?;
            let text = env.auto_local(text);
            let s: String = env.get_string(&text)?.into();
            return Err(invalid(format!(
                "bad kmer length {s} expected size {}",
                self.kmerLength
            )));
        }
        if kmerCount < 0 {
            return Err(invalid(format!("bad kmerCount {kmerCount}")));
        }
        let i = match self.position(&kmer) {
            Some(i) => i,
            None => {
                let i = self.counts.len();
                put(env, &self.countsByKMer, i, kmer.hashCode(), Some(i))?;
                self.index.insert(kmer.clone(), i);
                self.counts.push(CountedKmer { kmer, count: 0 });
                i
            }
        };
        self.counts[i].count = self.counts[i].count.wrapping_add(kmerCount);
        Ok(())
    }
    pub fn toString(&self) -> String {
        format!(
            "KMerCounter{{counting {} distinct kmers\n}}",
            self.counts.len()
        )
    }
}

pub(crate) fn get(
    env: &mut JNIEnv,
    map: &GlobalRef,
    i: usize,
    hash: i32,
) -> HtsResult<Option<usize>> {
    env.with_local_frame(12, |env| -> HtsResult<_> {
        let key = occurrence_matrix::key(env, i, hash)?;
        let item = invoke!(
            env,
            map.as_obj(),
            "get",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&key).into()]
        )?
        .l()?;
        if item.is_null() {
            Ok(None)
        } else {
            Ok(Some(
                invoke!(env, &item, "intValue", "()I", &[])?.i()? as usize
            ))
        }
    })
}
