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
    pub(crate) statistics: CacheStatistics,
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
    pub fn cacheHit(&mut self, query: &SimpleInterval) -> bool {
        let hit = self.cachedInterval
            .as_ref()
            .is_some_and(|interval| interval.contains(Some(query)));
        let counter = if hit {
            &mut self.statistics.numCacheHits
        } else {
            &mut self.statistics.numCacheMisses
        };
        *counter = counter.wrapping_add(1);
        hit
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
    pub fn getCachedFeaturesUpToStopPosition(&self, stop: i32) -> impl Iterator<Item = (i32, &GlobalRef)> {
        self.cache
            .iter()
            .take_while(move |record| record.start <= stop)
            // Indexed variant records have immutable coordinates. Return the position
            // captured by fill() to avoid a second JNI getStart for every match.
            .map(|record| (record.start, &record.record))
    }
}

/// Keep the query counters available after releasing cached features and the reader.
#[derive(Clone, Copy, Default)]
pub(crate) struct CacheStatistics {
    numCacheHits: i32,
    numCacheMisses: i32,
}

impl CacheStatistics {
    pub(crate) fn printCacheStatistics(&self, env: &mut JNIEnv, source: &str) -> HtsResult<()> {
        let total = self.numCacheHits.wrapping_add(self.numCacheMisses);
        let rate = if total > 0 {
            f64::from(self.numCacheHits) / f64::from(total) * 100.0
        } else {
            0.0
        };
        let name = if source.is_empty() { String::new() } else { format!("for data source {source}") };
        let name = env.new_string(name)?;
        let rate = env.new_object("java/lang/Double", "(D)V", &[rate.into()])?;
        let hits = env.new_object("java/lang/Integer", "(I)V", &[self.numCacheHits.into()])?;
        let total = env.new_object("java/lang/Integer", "(I)V", &[total.into()])?;
        let message = crate::logging_utils::format(
            env, "Cache hit rate %s was %.2f%% (%d out of %d total queries)",
            &[&name, &rate, &hits, &total],
        )?;
        crate::logging_utils::log(env, "org.broadinstitute.hellbender.engine.FeatureCache", "debug", &message)
    }
}
