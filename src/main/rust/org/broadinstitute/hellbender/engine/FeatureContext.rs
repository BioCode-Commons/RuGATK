//! Variant Walker's interval queries on a resolved FeatureInput.
//! The walker owns the reader. The context borrows it for one query so the
//! returned records cannot outlive, or be invalidated by, a cache update.
#![allow(non_snake_case)]

use crate::{
    feature_data_source::IndexedFeatureSource, feature_manager, reference_types::HtsResult,
    simple_interval::SimpleInterval,
};
use jni::{objects::GlobalRef, JNIEnv};

pub(crate) struct FeatureContext<'a> {
    source: Option<&'a mut IndexedFeatureSource>,
    interval: Option<&'a SimpleInterval>,
}

impl<'a> FeatureContext<'a> {
    pub(crate) fn new(
        source: Option<&'a mut IndexedFeatureSource>,
        interval: Option<&'a SimpleInterval>,
    ) -> Self {
        Self { source, interval }
    }

    fn getInterval(&self) -> Option<&'a SimpleInterval> {
        self.interval
    }

    fn getValuesForInterval(
        self,
        env: &mut JNIEnv,
        interval: Option<&SimpleInterval>,
    ) -> HtsResult<impl Iterator<Item = (i32, &'a GlobalRef)>> {
        let matches = match (self.source, interval) {
            (Some(source), Some(loc)) => Some(feature_manager::getFeatures(env, source, loc)?),
            _ => None,
        };
        Ok(matches.into_iter().flatten())
    }

    pub(crate) fn getValues(
        self,
        env: &mut JNIEnv,
    ) -> HtsResult<impl Iterator<Item = &'a GlobalRef>> {
        let interval = self.getInterval();
        Ok(self.getValuesForInterval(env, interval)?.map(|(_, record)| record))
    }

    pub(crate) fn getValuesAtStart(
        self,
        env: &mut JNIEnv,
        start: i32,
    ) -> HtsResult<impl Iterator<Item = &'a GlobalRef>> {
        let interval = self.getInterval();
        let features = self.getValuesForInterval(env, interval)?;
        Ok(Self::subsetToStartPosition(features, start))
    }

    fn subsetToStartPosition(
        features: impl Iterator<Item = (i32, &'a GlobalRef)>,
        start: i32,
    ) -> impl Iterator<Item = &'a GlobalRef> {
        features.filter_map(move |(position, record)| (position == start).then_some(record))
    }
}
