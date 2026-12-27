#![allow(non_snake_case)]
use crate::failure::Failure;
pub struct ScriptExecutorException(pub(crate) String);
impl ScriptExecutorException {
    pub fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
    pub(crate) fn asFailure(&self, class: &str) -> Failure {
        Failure(3, format!("{class}: {}", self.0))
    }
}
impl From<ScriptExecutorException> for Failure {
    fn from(err: ScriptExecutorException) -> Self {
        err.asFailure("org.broadinstitute.hellbender.utils.runtime.ScriptExecutorException")
    }
}
