use crate::{failure::Failure, script_executor_exception::ScriptExecutorException};

pub struct RScriptExecutorException(ScriptExecutorException);

impl RScriptExecutorException {
    pub fn new(message: impl Into<String>) -> Self {
        Self(ScriptExecutorException::new(message))
    }
}

impl From<RScriptExecutorException> for Failure {
    fn from(error: RScriptExecutorException) -> Self {
        error.0.asFailure("org.broadinstitute.hellbender.utils.R.RScriptExecutorException")
    }
}
