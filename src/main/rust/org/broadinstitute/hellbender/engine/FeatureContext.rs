//! Variant Walker's interval queries on a resolved FeatureInput.
//! The walker owns the reader. The context borrows it for one query so the
//! returned records cannot outlive, or be invalidated by, a cache update.
#![allow(non_snake_case)]

use crate::{
    feature_data_source::IndexedFeatureSource, feature_manager, reference_types::HtsResult,
    simple_interval::SimpleInterval,
};
use jni::{objects::GlobalRef, JNIEnv};

#[doc = include!("DoNotSubclass.rs")]
/// This concrete Rust type keeps its source and interval private.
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

/// Resolve the input for each request. An annotation queries its context
/// interval (which can span several bases) and then filters on featureStart.
/// The Java list retains the records when a subsequent query evicts them.
impl feature_manager::FeatureManager {
    pub fn getValuesAtStart<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        path: Option<&str>,
        tag: Option<&str>,
        interval: Option<&SimpleInterval>,
        featureStart: i32,
    ) -> HtsResult<jni::objects::JObject<'j>> {
        env.with_local_frame_returning_local(32, |env| {
            let Some(loc) = interval else {
                return Ok(env
                    .call_static_method(
                        "java/util/Collections",
                        "emptyList",
                        "()Ljava/util/List;",
                        &[],
                    )?
                    .l()?);
            };
            let source = path
                .map(|p| self.lookupDataSource(env, p, tag))
                .transpose()?;
            let context = FeatureContext::new(source, Some(loc));
            let records = context.getValuesAtStart(env, featureStart)?;
            let list = env.new_object("java/util/ArrayList", "()V", &[])?;
            for item in records {
                crate::instance_method::invoke!(
                    env,
                    &list,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[item.as_obj().into()]
                )?;
            }
            Ok(list)
        })
    }
}
