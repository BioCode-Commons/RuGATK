//! One warning per logger, shared by all callers of that logger.
#![allow(non_snake_case)]
use std::sync::Once;

pub struct OneShotLogger {
    name: &'static str,
    hasWarned: Once,
}

impl OneShotLogger {
    pub const fn new(name: &'static str) -> Self {
        Self { name, hasWarned: Once::new() }
    }

    pub fn warn(&self, enabled: bool, message: &str) {
        self.warnSupplier(enabled, || message);
    }

    /// As in OneShotLogger.warn(Supplier), the first call consumes the
    /// warning even if the current log level suppresses its supplier.
    pub fn warnSupplier<T: std::fmt::Display>(&self, enabled: bool, supplier: impl FnOnce() -> T) {
        self.hasWarned.call_once(|| {
            if enabled {
                eprintln!("WARN  {} - {}", self.name, supplier());
            }
        });
    }
}
