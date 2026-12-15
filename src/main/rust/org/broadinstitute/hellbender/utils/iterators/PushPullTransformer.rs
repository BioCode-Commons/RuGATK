//! Stateful transformation of JVM objects retained across local frames.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::collections::VecDeque;

pub trait PushPullTransformer {
    fn submit(&mut self, env: &mut JNIEnv, item: &JObject) -> HtsResult<()>;
    fn hasFinalizedItems(&self) -> bool;
    fn consumeFinalizedItems(&mut self) -> VecDeque<GlobalRef>;
    fn signalEndOfInput(&mut self, env: &mut JNIEnv) -> HtsResult<()>;
}
