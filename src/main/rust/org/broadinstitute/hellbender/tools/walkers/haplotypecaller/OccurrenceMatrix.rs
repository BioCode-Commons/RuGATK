//! Non-co-occurrence of events on assembled haplotypes.
#![allow(non_snake_case)]
use crate::{
    haplotype_event::Event, instance_method::invoke, logging_utils, reference_types::HtsResult,
};
use jni::{
    objects::{JObject, JObjectArray},
    JNIEnv,
};
use std::collections::HashMap;

fn boxed<'j>(env: &mut JNIEnv<'j>, n: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[n.into()],
        )?
        .l()?)
}

/// Rust retains the object and resolves equality. Map.Entry hashes its two
/// members with XOR, preserving the original hash even for colliding keys.
pub fn key<'j>(env: &mut JNIEnv<'j>, index: usize, hash: i32) -> HtsResult<JObject<'j>> {
    let id = boxed(env, index as i32)?;
    let id = env.auto_local(id);
    let mask = boxed(env, index as i32 ^ hash)?;
    let mask = env.auto_local(mask);
    Ok(env.new_object(
        "java/util/AbstractMap$SimpleImmutableEntry",
        "(Ljava/lang/Object;Ljava/lang/Object;)V",
        &[(&*id).into(), (&*mask).into()],
    )?)
}

pub fn index(env: &mut JNIEnv, key: &JObject) -> HtsResult<usize> {
    let id = invoke!(env, key, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
    let id = env.auto_local(id);
    Ok(invoke!(env, &*id, "intValue", "()I", &[])?.i()? as usize)
}

pub(crate) fn indices(env: &mut JNIEnv, set: &JObject) -> HtsResult<Vec<usize>> {
    let a = invoke!(env, set, "toArray", "()[Ljava/lang/Object;", &[])?.l()?;
    let a = env.auto_local(JObjectArray::from(a));
    (0..env.get_array_length(&*a)?)
        .map(|i| {
            let k = env.get_object_array_element(&*a, i)?;
            let k = env.auto_local(k);
            index(env, &k)
        })
        .collect()
}

/// CollectionUtil.DefaultingMap extends HashMap and inserts on the first
/// get(). Rows with no events never cause a get() and must stay absent.
pub fn rowOrder(env: &mut JNIEnv, rows: &[(usize, i32)]) -> HtsResult<Vec<usize>> {
    env.with_local_frame(16, |env| {
        let map = env.new_object("java/util/HashMap", "()V", &[])?;
        for &(id, hash) in rows {
            let k = key(env, id, hash)?;
            let k = env.auto_local(k);
            invoke!(
                env,
                &map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&*k).into(), (&*k).into()]
            )?;
        }
        let keys = invoke!(env, &map, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        indices(env, &keys)
    })
}

/// The column numbers are assigned on first encounter. Upstream iterates
/// col2idx solely to restore this same order by column number.
pub struct OccurrenceMatrix<'a> {
    pub colNames: Vec<&'a Event>,
    hashes: Vec<i32>,
    occurrenceMatrix: Vec<Vec<bool>>,
}

impl<'a> OccurrenceMatrix<'a> {
    pub fn new(env: &mut JNIEnv, rows: &[Vec<&'a Event>], order: &[usize]) -> HtsResult<Self> {
        let mut byHash: HashMap<i32, Vec<usize>> = HashMap::new();
        let mut colNames: Vec<&Event> = Vec::new();
        let mut hashes = Vec::new();
        let mut matrix = Vec::with_capacity(order.len());
        for &r in order {
            let mut row = vec![false; colNames.len()];
            for &col in &rows[r] {
                let hash = col.hashCode(env)?;
                let bucket = byHash.entry(hash).or_default();
                let mut existing = None;
                for &i in bucket.iter() {
                    if std::ptr::eq(col, colNames[i]) || col.equals(env, colNames[i])? {
                        existing = Some(i);
                        break;
                    }
                }
                if let Some(i) = existing {
                    row[i] = true;
                } else {
                    bucket.push(colNames.len());
                    colNames.push(col);
                    hashes.push(hash);
                    row.push(true);
                }
            }
            matrix.push(row);
        }
        for row in &mut matrix {
            row.resize(colNames.len(), false);
        }
        Ok(Self {
            colNames,
            hashes,
            occurrenceMatrix: matrix,
        })
    }

    pub fn nonCoOcurringColumns(&self) -> Vec<(usize, usize)> {
        let mut pairs = Vec::new();
        for i in 0..self.colNames.len() {
            for j in i + 1..self.colNames.len() {
                if !self.occurrenceMatrix.iter().any(|row| row[i] & row[j]) {
                    pairs.push((i, j));
                }
            }
        }
        pairs
    }

    pub fn getIndependentSets(
        &self,
        env: &mut JNIEnv,
        pairs: &[(usize, usize)],
    ) -> HtsResult<Vec<Vec<&'a Event>>> {
        env.with_local_frame(32 + self.colNames.len() as i32, |env| {
            let edge = env.find_class("org/jgrapht/graph/DefaultEdge")?;
            let graph = env.new_object(
                "org/jgrapht/graph/SimpleGraph",
                "(Ljava/lang/Class;)V",
                &[(&edge).into()],
            )?;
            let mut vertices = Vec::with_capacity(self.colNames.len());
            for (i, &hash) in self.hashes.iter().enumerate() {
                let v = key(env, i, hash)?;
                invoke!(
                    env,
                    &graph,
                    "addVertex",
                    "(Ljava/lang/Object;)Z",
                    &[(&v).into()]
                )?;
                vertices.push(v);
            }
            for &(i, j) in pairs {
                let e = invoke!(
                    env,
                    &graph,
                    "addEdge",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&vertices[i]).into(), (&vertices[j]).into()]
                )?
                .l()?;
                if !e.is_null() {
                    env.delete_local_ref(e)?;
                }
            }
            let ci = env.new_object(
                "org/jgrapht/alg/ConnectivityInspector",
                "(Lorg/jgrapht/Graph;)V",
                &[(&graph).into()],
            )?;
            let sets = invoke!(env, &ci, "connectedSets", "()Ljava/util/List;", &[])?.l()?;
            let count = invoke!(env, &sets, "size", "()I", &[])?.i()?;
            let mut result = Vec::with_capacity(count as usize);
            for i in 0..count {
                let set = invoke!(env, &sets, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let set = env.auto_local(set);
                result.push(
                    indices(env, &set)?
                        .into_iter()
                        .map(|j| self.colNames[j])
                        .collect(),
                );
            }
            self.debug(env, &result)?;
            Ok(result)
        })
    }

    fn debug(&self, env: &mut JNIEnv, sets: &[Vec<&Event>]) -> HtsResult<()> {
        const OWNER: &str =
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.OccurrenceMatrix";
        let logger = logging_utils::getLogger(env, OWNER)?;
        if !invoke!(env, &logger, "isDebugEnabled", "()Z", &[])?.z()? {
            return Ok(());
        }
        let cols = boxed(env, self.colNames.len() as i32)?;
        let n = boxed(env, sets.len() as i32)?;
        let msg = logging_utils::formatJava(
            env,
            "GIS: Received %d alleles that generate %d connected components",
            &[&cols, &n],
        )?;
        invoke!(
            env,
            &logger,
            "debug",
            "(Ljava/lang/String;)V",
            &[(&msg).into()]
        )?;
        let msg = env.new_string("GIS: Here are the components:")?;
        invoke!(
            env,
            &logger,
            "debug",
            "(Ljava/lang/String;)V",
            &[(&msg).into()]
        )?;
        for (i, set) in sets.iter().enumerate() {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let mut text = String::new();
                for event in set {
                    text.push(' ');
                    text.push_str(&event.toString(env)?);
                }
                let idx = boxed(env, i as i32)?;
                let s = env.new_string(text)?;
                let msg = logging_utils::formatJava(env, "---- GIS: (%d) %s", &[&idx, &s])?;
                invoke!(
                    env,
                    &logger,
                    "debug",
                    "(Ljava/lang/String;)V",
                    &[(&msg).into()]
                )?;
                Ok(())
            })?;
        }
        Ok(())
    }
}
