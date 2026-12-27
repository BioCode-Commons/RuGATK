use crate::{failure::Failure, script_executor_exception::ScriptExecutorException};
pub struct PythonScriptExecutorException(ScriptExecutorException);
impl PythonScriptExecutorException {
    pub fn new(msg: impl Into<String>) -> Self {
        Self(ScriptExecutorException::new(msg))
    }
}
impl From<PythonScriptExecutorException> for Failure {
    fn from(err: PythonScriptExecutorException) -> Self {
        err.0
            .asFailure("org.broadinstitute.hellbender.utils.python.PythonScriptExecutorException")
    }
}
