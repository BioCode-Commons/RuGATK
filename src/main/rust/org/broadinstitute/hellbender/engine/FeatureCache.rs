//! Ordered records from a single indexed query and its lookahead window.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    simple_interval::{Locatable, SimpleInterval},
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::util::formatter::DoubleFormat;
use std::{collections::VecDeque, io::Write, sync::LazyLock};

/// Only the two inclusive coordinates are needed after the reader has
/// selected the contig. A bounds-only reader need not retain the full record.
pub trait CacheRecord {
    fn start(&self) -> i32;
    fn end(&self) -> i32;
}

impl CacheRecord for (i32, i32) {
    fn start(&self) -> i32 { self.0 }
    fn end(&self) -> i32 { self.1 }
}

impl CacheRecord for SimpleInterval {
    fn start(&self) -> i32 { self.getStart() }
    fn end(&self) -> i32 { self.getEnd() }
}

impl CacheRecord for VariantContext {
    fn start(&self) -> i32 { self.getStart() }
    fn end(&self) -> i32 { self.getEnd() }
}

pub struct FeatureCache<F> {
    cache: VecDeque<F>,
    // Keep the original interval and move just its lower bound on a hit.
    // This avoids copying the contig name on every trim.
    cachedInterval: Option<SimpleInterval>,
    cacheStart: i32,
    statistics: CacheStatistics,
}

impl<F> Default for FeatureCache<F> {
    fn default() -> Self {
        Self::new()
    }
}

impl<F> FeatureCache<F> {
    pub fn new() -> Self {
        Self {
            cache: VecDeque::new(),
            cachedInterval: None,
            cacheStart: 0,
            statistics: CacheStatistics::default(),
        }
    }

    fn interval(&self, method: &str) -> HtsResult<&SimpleInterval> {
        self.cachedInterval.as_ref().ok_or_else(|| {
            Failure(3, format!(
                "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.{method}()\" because \"this.cachedInterval\" is null"
            ))
        })
    }

    pub fn getContig(&self) -> HtsResult<&str> {
        Ok(self.interval("getContig")?.getContig())
    }

    pub fn getCacheStart(&self) -> HtsResult<i32> {
        self.interval("getStart")?;
        Ok(self.cacheStart)
    }

    pub fn getCacheEnd(&self) -> HtsResult<i32> {
        Ok(self.interval("getEnd")?.getEnd())
    }

    pub fn isEmpty(&self) -> bool {
        self.cache.is_empty()
    }

    pub fn getNumCacheHits(&self) -> i32 {
        self.statistics.numCacheHits
    }

    pub fn getNumCacheMisses(&self) -> i32 {
        self.statistics.numCacheMisses
    }

    pub fn fill(&mut self, featureIter: impl IntoIterator<Item = F>, interval: SimpleInterval) {
        self.cache.clear();
        self.cache.extend(featureIter);
        self.cacheStart = interval.getStart();
        self.cachedInterval = Some(interval);
    }

    /// A failing iterator leaves the already delivered prefix in the queue.
    /// As in fill(), publish the new bounds only after reading the last item.
    pub(crate) fn tryFill(
        &mut self,
        featureIter: impl IntoIterator<Item = HtsResult<F>>,
        interval: SimpleInterval,
    ) -> HtsResult<()> {
        self.cache.clear();
        for feature in featureIter {
            self.cache.push_back(feature?);
        }
        self.cacheStart = interval.getStart();
        self.cachedInterval = Some(interval);
        Ok(())
    }

    pub fn cacheHit(&mut self, interval: &dyn Locatable) -> bool {
        self.cacheHitBounds(interval.getContig(), interval.getStart(), interval.getEnd())
    }

    pub(crate) fn cacheHitBounds(&mut self, contig: Option<&str>, start: i32, stop: i32) -> bool {
        // An empty query result still covers the entire queried interval.
        let hit = self.cachedInterval.as_ref().is_some_and(|interval| {
            Some(interval.getContig()) == contig
                && self.cacheStart <= start
                && interval.getEnd() >= stop
        });
        let counter = if hit {
            &mut self.statistics.numCacheHits
        } else {
            &mut self.statistics.numCacheMisses
        };
        *counter = counter.wrapping_add(1);
        hit
    }

    pub fn statistics(&self) -> CacheStatistics {
        self.statistics
    }

    pub fn printCacheStatistics(&self) {
        self.printCacheStatisticsFor("");
    }

    pub fn printCacheStatisticsFor(&self, sourceName: &str) {
        self.statistics.printCacheStatistics(sourceName);
    }
}

impl<F: CacheRecord> FeatureCache<F> {
    pub fn trimToNewStartPosition(&mut self, newStart: i32) -> HtsResult<()> {
        let end = self.getCacheEnd()?;
        if newStart > end {
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: BUG: attempted to trim Feature cache to an improper new start position ({newStart}). Cache stop = {end}"
            )));
        }

        // The prefix may contain short expired records behind long surviving
        // ones. Pack survivors backwards in their original order, then drain
        // only the discarded prefix. The untouched suffix never moves.
        let prefix = self.cache.iter().take_while(|f| f.start() < newStart).count();
        let mut first = prefix;
        for i in (0..prefix).rev() {
            if self.cache[i].end() >= newStart {
                first -= 1;
                if i != first {
                    self.cache.swap(i, first);
                }
            }
        }
        if first > 0 {
            self.cache.drain(..first);
        }
        SimpleInterval::validatePositions(Some(self.getContig()?), newStart, end)
            .map_err(|e| Failure(3, e.to_string()))?;
        self.cacheStart = newStart;
        Ok(())
    }

    pub fn getCachedFeaturesUpToStopPosition(&self, stopPosition: i32) -> impl Iterator<Item = &F> {
        self.cache.iter().take_while(move |feature| feature.start() <= stopPosition)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct CacheStatistics {
    numCacheHits: i32,
    numCacheMisses: i32,
}

impl CacheStatistics {
    pub fn message(&self, sourceName: &str) -> String {
        static FORMAT: LazyLock<DoubleFormat<'static>> =
            LazyLock::new(|| DoubleFormat::parse("%.2f").expect("fixed cache hit rate format"));
        let total = self.numCacheHits.wrapping_add(self.numCacheMisses);
        let rate = if total > 0 {
            f64::from(self.numCacheHits) / f64::from(total) * 100.0
        } else {
            0.0
        };
        let rate = FORMAT.format(rate).expect("valid double format");
        let name = if sourceName.is_empty() {
            String::new()
        } else {
            format!("for data source {sourceName}")
        };
        format!(
            "Cache hit rate {name} was {rate}% ({} out of {total} total queries)",
            self.numCacheHits
        )
    }

    pub fn printCacheStatistics(&self, sourceName: &str) {
        if crate::command_line_program_native::debugEnabled() {
            let _ = writeln!(std::io::stderr().lock(), "DEBUG FeatureCache - {}", self.message(sourceName));
        }
    }
}
