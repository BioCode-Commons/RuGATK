//! BwaMemIndexCache from GATK 4.7.0.0. One instance per image name within
//! this process. Distributed scheduling is left to the enclosing executor.
#![allow(non_snake_case)]
pub use crate::bwa_mem_index::{BwaMemIndex, IndexLease};
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::HashMap};
use std::sync::{Arc, LazyLock, Mutex, MutexGuard};

type Cache = HashMap<JStr, Arc<BwaMemIndex>>;
static INSTANCES: LazyLock<Mutex<Cache>> = LazyLock::new(|| Mutex::new(Cache::new()));
fn instances() -> MutexGuard<'static, Cache> {
    INSTANCES
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

fn nonNull(message: &str) -> Failure {
    exception("java.lang.IllegalArgumentException", message)
}
fn unsupported<T>(_: T) -> Failure {
    Failure(
        69,
        "BWA index cache exceeded supported JDK HashMap buckets".into(),
    )
}

pub struct BwaMemIndexCache;
impl BwaMemIndexCache {
    /// # Safety
    /// Any nonempty readable image at this path must have been produced by
    /// the pinned BWA release and stay unchanged until the index is closed.
    /// BWA's mmap reader does not validate arbitrary binary inputs.
    pub unsafe fn getInstance(indexImageFile: Option<&str>) -> HtsResult<Arc<BwaMemIndex>> {
        let name = indexImageFile
            .ok_or_else(|| nonNull("the index image file name provided cannot be null"))?;
        let key = JStr::from(name);
        let mut cache = instances();
        if let Some(index) = cache.get(&key).map_err(unsupported)? {
            return Ok(Arc::clone(index));
        }
        // SAFETY: the caller supplies the same guarantees as openImage.
        let instance = Arc::new(unsafe { BwaMemIndex::openImage(name)? });
        cache.put(key, Arc::clone(&instance)).map_err(unsupported)?;
        Ok(instance)
    }
    pub fn closeInstance(indexImageFile: Option<&str>) -> HtsResult<()> {
        let key = JStr::from(
            indexImageFile.ok_or_else(|| nonNull("the input image file cannot be null"))?,
        );
        let mut cache = instances();
        if let Some(index) = cache.get(&key).map_err(unsupported)? {
            index.close()?;
            cache.remove(&key).map_err(unsupported)?;
        }
        Ok(())
    }
    /// Overload taking a cached index object. Identity matters after reopening.
    pub fn closeInstanceByIndex(instance: Option<&Arc<BwaMemIndex>>) -> HtsResult<()> {
        let instance = instance.ok_or_else(|| nonNull("the input index cannot be null"))?;
        let mut cache = instances();
        let key = cache
            .entrySet()
            .map_err(unsupported)?
            .find_map(|(key, index)| Arc::ptr_eq(index, instance).then(|| key.clone()));
        if let Some(key) = key {
            instance.close()?;
            cache.remove(&key).map_err(unsupported)?;
        }
        Ok(())
    }
    pub fn closeInstances() -> HtsResult<()> {
        let mut cache = instances();
        // Snapshot the keys in JDK iteration order so a failed close stops
        // at exactly the same entry and retains that entry and all successors.
        let keys: Vec<_> = cache.keySet().map_err(unsupported)?.cloned().collect();
        for key in keys {
            if let Some(index) = cache.get(&key).map_err(unsupported)? {
                index.close()?;
                cache.remove(&key).map_err(unsupported)?;
            }
        }
        Ok(())
    }
}
