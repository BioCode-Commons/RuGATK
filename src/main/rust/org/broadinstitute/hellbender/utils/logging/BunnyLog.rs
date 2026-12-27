//! Format related START, STEPEND and END messages with a shared log ID.
#![allow(non_snake_case)]

use rupicard_jdk::java::util::random::Random;
use std::{
    sync::{
        atomic::{AtomicBool, AtomicI64, Ordering},
        OnceLock,
    },
    time::{Instant, SystemTime, UNIX_EPOCH},
};

static ENABLED: AtomicBool = AtomicBool::new(true);

pub struct BunnyLog<'a> {
    optLogger: Option<&'a (dyn Fn(&str) + Sync)>,
    id: String,
}

// JDK 17 Random() combines a per-construction uniquifier with nanoTime().
// Anchor the monotonic clock once, independently of the analysis RNG.
fn randomSeed() -> i64 {
    static SEED: AtomicI64 = AtomicI64::new(8_682_522_807_148_012);
    static ORIGIN: OnceLock<(i64, Instant)> = OnceLock::new();
    let mut current = SEED.load(Ordering::Relaxed);
    let uniquifier = loop {
        let next = current.wrapping_mul(1_181_783_497_276_652_981);
        match SEED.compare_exchange_weak(current, next, Ordering::Relaxed, Ordering::Relaxed) {
            Ok(_) => break next,
            Err(value) => current = value,
        }
    };
    let (base, start) = ORIGIN.get_or_init(|| {
        let base = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos() as i64;
        (base, Instant::now())
    });
    uniquifier ^ base.wrapping_add(start.elapsed().as_nanos() as i64)
}

// Random.nextLong() adds a sign-extended low int, including its possible
// borrow from the high word. Concatenating unsigned halves would differ.
fn nextLong(random: &mut Random) -> i64 {
    let high = i64::from(random.nextInt()) << 32;
    high.wrapping_add(i64::from(random.nextInt()))
}

impl Default for BunnyLog<'_> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> BunnyLog<'a> {
    #[allow(non_upper_case_globals)]
    pub const bunny: &'static str = "=[**]=";

    pub fn new() -> Self {
        Self {
            optLogger: None,
            id: nextLong(&mut Random::new(randomSeed())).to_string(),
        }
    }

    /// The callback corresponds to Logger.info(String).
    pub fn withLogger(logger: &'a (dyn Fn(&str) + Sync)) -> Self {
        Self {
            optLogger: Some(logger),
            ..Self::new()
        }
    }

    pub fn setEnabled(enabled: bool) {
        ENABLED.store(enabled, Ordering::Relaxed);
    }

    pub fn start<'s>(&self, name: impl Into<Option<&'s str>>) -> String {
        let name = name.into().unwrap_or("null");
        self.info(format!("{} START {} {name}", Self::bunny, self.id))
    }

    pub fn stepEnd<'s>(&self, stepName: impl Into<Option<&'s str>>) -> String {
        let stepName = stepName.into().unwrap_or("null");
        self.info(format!("{} STEPEND {} {stepName}", Self::bunny, self.id))
    }

    pub fn end(&self) -> String {
        self.info(format!("{} END {}", Self::bunny, self.id))
    }

    fn info(&self, message: String) -> String {
        if ENABLED.load(Ordering::Relaxed) {
            if let Some(logger) = self.optLogger {
                logger(&message);
            }
        }
        message
    }
}
