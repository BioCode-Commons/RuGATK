//! HaplotypeCallerGenotypingDebugger, for native genotyper callers.
//! Like GATK 4.7 this is a process-wide stream with synchronized lines.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::fs::File;
use std::io::Write;
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Mutex,
};

static ENABLED: AtomicBool = AtomicBool::new(false);
static GENOTYPER_DEBUG_OUT_STREAM: Mutex<Option<File>> = Mutex::new(None);

pub struct HaplotypeCallerGenotypingDebugger;

impl HaplotypeCallerGenotypingDebugger {
    pub fn initialize(debugLocation: &str) -> HtsResult<()> {
        let failure = || {
            Failure(2,format!("Couldn't write file {debugLocation} because Provided argument for genotyper debug location could not be created"))
        };
        let location = HtsPath::new(debugLocation).map_err(|_| failure())?;
        let mut stream = GENOTYPER_DEBUG_OUT_STREAM
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        let path = location.toPath().map_err(|_| failure())?;
        let output = File::create(path).map_err(|_| failure())?;
        *stream = Some(output);
        ENABLED.store(true, Ordering::Release);
        Ok(())
    }
    pub fn isEnabled() -> bool {
        ENABLED.load(Ordering::Acquire)
    }
    pub fn println(debug: &str) {
        let mut stream = GENOTYPER_DEBUG_OUT_STREAM
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        if let Some(out) = stream.as_mut() {
            // PrintStream records write errors internally and does not
            // propagate them into likelihood calculations.
            let _ = writeln!(out, "{debug}");
        }
    }
    pub fn close() {
        // The Java static field still references a closed PrintStream.
        // isEnabled therefore remains true, and further lines are ignored.
        GENOTYPER_DEBUG_OUT_STREAM
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take();
    }
}
