//! ProgressMeter behavior on the PrintReadsHeader traversal, which never calls update.
#![allow(non_snake_case)]
use crate::logging_utils::{format, log};
use crate::reference_types::{Failure, HtsResult};
use jni::JNIEnv;

const OWNER: &str = "org.broadinstitute.hellbender.engine.ProgressMeter";
pub(crate) struct ProgressMeter {
    started: Option<i64>,
}
impl ProgressMeter {
    pub(crate) fn new(secondsBetweenUpdates: f64) -> HtsResult<Self> {
        if secondsBetweenUpdates > 0.0 {
            Ok(Self { started: None })
        } else {
            Err(Failure(
                3,
                "java.lang.IllegalArgumentException: secondsBetweenUpdates must be > 0.0".into(),
            ))
        }
    }
    pub(crate) fn start(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        log(env, OWNER, "info", "Starting traversal")?;
        let locus = env.new_string("Current Locus")?;
        let elapsed = env.new_string("Elapsed Minutes")?;
        let records = env.new_string("Records Processed")?;
        let rate = env.new_string("Records/Minute")?;
        let header = format(
            env,
            "%20s  %15s  %20s  %15s",
            &[&locus, &elapsed, &records, &rate],
        )?;
        log(env, OWNER, "info", &header)?;
        self.started = Some(
            env.call_static_method("java/lang/System", "currentTimeMillis", "()J", &[])?
                .j()?,
        );
        Ok(())
    }
    pub(crate) fn stop(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let now = env
            .call_static_method("java/lang/System", "currentTimeMillis", "()J", &[])?
            .j()?;
        let start = self
            .started
            .take()
            .ok_or_else(|| Failure(3, "the progress meter has not been started yet".into()))?;
        let elapsed = (now - start) as f64 / 60000.0;
        let minutes = env.new_object("java/lang/Double", "(D)V", &[elapsed.into()])?;
        let speed = env.new_object("java/lang/Double", "(D)V", &[(0.0 / elapsed).into()])?;
        let count = env.new_object("java/lang/Long", "(J)V", &[0i64.into()])?;
        let locus = env.new_string("unmapped")?;
        let msg = format(
            env,
            "%20s  %15.1f  %20d  %15.1f",
            &[&locus, &minutes, &count, &speed],
        )?;
        log(env, OWNER, "info", &msg)?;
        let msg = format(
            env,
            "Traversal complete. Processed %d total records in %.1f minutes.",
            &[&count, &minutes],
        )?;
        log(env, OWNER, "info", &msg)
    }
}
