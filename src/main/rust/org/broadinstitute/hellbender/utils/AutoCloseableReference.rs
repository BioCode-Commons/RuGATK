//! GATK 4.7.0.0 reference with a caller-defined, one-shot close action.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};

/// Call close explicitly so a failing action is visible to the caller.
/// A borrowed subject may continue to be used through its owner after closure.
#[must_use = "call close to invoke the supplied action"]
pub struct AutoCloseableReference<T, F> {
    pending: Option<(T, F)>,
}

impl<T, F: FnOnce(T) -> HtsResult<()>> AutoCloseableReference<T, F> {
    pub fn of(subject: T, closeAction: F) -> Self {
        Self { pending: Some((subject, closeAction)) }
    }

    pub fn ofChecked(subject: Option<T>, closeAction: Option<F>) -> HtsResult<Self> {
        let null = || Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        );
        let action = closeAction.ok_or_else(null)?;
        Ok(Self::of(subject.ok_or_else(null)?, action))
    }

    fn alreadyClosed() -> Failure {
        Failure(3, "java.lang.IllegalStateException: reference already closed".into())
    }

    pub fn get(&self) -> HtsResult<&T> {
        self.pending.as_ref().map(|(subject, _)| subject).ok_or_else(Self::alreadyClosed)
    }

    /// Mutable access for stateful subjects such as an open reader.
    pub fn getMut(&mut self) -> HtsResult<&mut T> {
        self.pending.as_mut().map(|(subject, _)| subject).ok_or_else(Self::alreadyClosed)
    }

    pub fn close(&mut self) -> HtsResult<()> {
        // Clear the reference before invoking the action, even if it fails.
        if let Some((subject, action)) = self.pending.take() {
            action(subject)?;
        }
        Ok(())
    }

    pub fn isClosed(&self) -> bool {
        self.pending.is_none()
    }
}
