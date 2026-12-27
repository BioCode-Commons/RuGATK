#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    script_executor::ScriptExecutor,
};
pub const PYTHON_EXTENSION: &str = ".py";
#[derive(Clone, Copy)]
pub enum PythonExecutableName {
    PYTHON,
    PYTHON3,
}
impl PythonExecutableName {
    pub fn getExecutableName(self) -> &'static str {
        match self {
            Self::PYTHON => "python",
            Self::PYTHON3 => "python3",
        }
    }
}
pub struct PythonExecutorBase(ScriptExecutor);
impl PythonExecutorBase {
    pub fn new(
        pythonExecutableName: PythonExecutableName,
        ensureExecutableExists: bool,
    ) -> HtsResult<Self> {
        let script = ScriptExecutor::new(pythonExecutableName.getExecutableName());
        if ensureExecutableExists && !script.externalExecutableExists() {
            return Err(script.executableMissing());
        }
        Ok(Self(script))
    }
    pub fn getScriptException(&self, message: String) -> Failure {
        crate::python_script_executor_exception::PythonScriptExecutorException::new(message).into()
    }
}
impl std::ops::Deref for PythonExecutorBase {
    type Target = ScriptExecutor;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl std::ops::DerefMut for PythonExecutorBase {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
