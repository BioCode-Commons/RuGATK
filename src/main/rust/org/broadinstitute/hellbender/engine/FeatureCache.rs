//! Forward-window feature caching used by FeatureDataSource.queryAndPrefetch.
#![allow(non_snake_case)]
use crate::{reference_types::HtsResult, simple_interval::SimpleInterval};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;

struct CachedFeature {
    record: GlobalRef,
    start: i32,
    end: i32,
}

#[derive(Default)]
pub(crate) struct FeatureCache {
    cachedInterval: Option<SimpleInterval>,
    cache: VecDeque<CachedFeature>,
}
impl FeatureCache {
    pub fn fill(
        &mut self,
        env: &mut JNIEnv,
        iter: &JObject,
        interval: SimpleInterval,
    ) -> HtsResult<()> {
        self.cache.clear();
        while env.call_method(iter, "hasNext", "()Z", &[])?.z()? {
            self.cache
                .push_back(env.with_local_frame(5, |env| -> HtsResult<_> {
                    let record = env
                        .call_method(iter, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    Ok(CachedFeature {
                        record: env.new_global_ref(&record)?,
                        start: env.call_method(&record, "getStart", "()I", &[])?.i()?,
                        end: env.call_method(&record, "getEnd", "()I", &[])?.i()?,
                    })
                })?);
        }
        self.cachedInterval = Some(interval);
        Ok(())
    }
    pub fn cacheHit(&self, query: &SimpleInterval) -> bool {
        self.cachedInterval
            .as_ref()
            .is_some_and(|interval| interval.contains(Some(query)))
    }
    pub fn trimToNewStartPosition(&mut self, start: i32) {
        let mut retained = Vec::new();
        while self
            .cache
            .front()
            .is_some_and(|record| record.start < start)
        {
            let record = self.cache.pop_front().expect("front exists");
            if record.end >= start {
                retained.push(record);
            }
        }
        for feature in retained.into_iter().rev() {
            self.cache.push_front(feature);
        }
        let old = self.cachedInterval.as_ref().expect("cache hit");
        self.cachedInterval = Some(
            SimpleInterval::new(Some(old.getContig()), start, old.getEnd())
                .expect("start lies in the cached interval"),
        );
    }
    pub fn getCachedFeaturesUpToStopPosition(&self, stop: i32) -> impl Iterator<Item = &GlobalRef> {
        self.cache
            .iter()
            .take_while(move |record| record.start <= stop)
            .map(|record| &record.record)
    }
}
