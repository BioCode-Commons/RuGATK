//! Callback order for a walker making two complete traversals.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use crate::simple_interval::SimpleInterval;
use jni::{objects::JObject, JNIEnv};

pub(crate) trait TwoPassVariantWalker {
    fn firstPassApply(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        loc: &SimpleInterval,
    ) -> HtsResult<()>;
    fn secondPassApply(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        loc: &SimpleInterval,
    ) -> HtsResult<()>;
    fn afterFirstPass(&mut self, env: &mut JNIEnv) -> HtsResult<()>;
    fn numberOfPasses() -> i32 {
        2
    }
    fn nthPassApply(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        loc: &SimpleInterval,
        n: i32,
    ) -> HtsResult<()> {
        match n {
            0 => self.firstPassApply(env, vc, loc),
            1 => self.secondPassApply(env, vc, loc),
            _ => Err(unexpected(n)),
        }
    }
    fn afterNthPass(&mut self, env: &mut JNIEnv, n: i32) -> HtsResult<()> {
        if n == 0 {
            self.afterFirstPass(env)?;
        }
        if n > 1 {
            return Err(unexpected(n));
        }
        Ok(())
    }
}
fn unexpected(n: i32) -> Failure {
    Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: This two-pass walker should never reach (zero-indexed) pass {n}"))
}
