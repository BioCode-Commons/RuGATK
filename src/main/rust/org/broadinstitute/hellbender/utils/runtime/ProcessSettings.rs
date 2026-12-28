//! Borrow the argument list from the script executor until the process exits.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    input_stream_settings::InputStreamSettings,
    output_stream_settings::OutputStreamSettings,
};
use std::{
    borrow::Cow,
    collections::BTreeMap,
    path::{Path, PathBuf},
};
pub struct ProcessSettings<'a> {
    command: Cow<'a, [String]>,
    environment: Option<BTreeMap<String, String>>,
    directory: Option<PathBuf>,
    redirectErrorStream: bool,
    pub(crate) stdinSettings: InputStreamSettings,
    pub(crate) stdoutSettings: OutputStreamSettings,
    pub(crate) stderrSettings: OutputStreamSettings,
}
impl ProcessSettings<'static> {
    /// Interactive callers assemble their command at start-up and keep it
    /// alive after returning to the caller. Ordinary commands remain borrowed.
    pub fn fromOwnedCommand(command: Vec<String>) -> Self {
        Self { command: Cow::Owned(command), ..Self::new(&[]) }
    }
}

impl<'a> ProcessSettings<'a> {
    pub fn new(command: &'a [String]) -> Self {
        Self::withSettings(command, false, None, None, None, None, None)
    }
    pub fn withSettings(
        command: &'a [String],
        redirectErrorStream: bool,
        directory: Option<PathBuf>,
        environment: Option<BTreeMap<String, String>>,
        stdinSettings: Option<InputStreamSettings>,
        stdoutSettings: Option<OutputStreamSettings>,
        stderrSettings: Option<OutputStreamSettings>,
    ) -> Self {
        Self {
            command: Cow::Borrowed(command),
            environment,
            directory,
            redirectErrorStream,
            stdinSettings: stdinSettings.unwrap_or_default(),
            stdoutSettings: stdoutSettings.unwrap_or_default(),
            stderrSettings: stderrSettings.unwrap_or_default(),
        }
    }
    /// Validate arguments at a nullable language boundary. A Rust slice of
    /// strings already enforces both non-null constraints in the normal path.
    pub fn checkCommand(command: Option<&[Option<String>]>) -> HtsResult<()> {
        let c = command.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        if c.iter().any(Option::is_none) {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Command is not allowed to contain nulls"
                    .into(),
            ));
        }
        Ok(())
    }
    pub fn getCommand(&self) -> &[String] {
        &self.command
    }
    pub fn getCommandString(&self) -> String {
        self.command.join(" ")
    }
    pub fn setCommand(&mut self, command: &'a [String]) {
        self.command = Cow::Borrowed(command)
    }
    pub fn isRedirectErrorStream(&self) -> bool {
        self.redirectErrorStream
    }
    pub fn setRedirectErrorStream(&mut self, value: bool) {
        self.redirectErrorStream = value
    }
    pub fn getDirectory(&self) -> Option<&Path> {
        self.directory.as_deref()
    }
    pub fn setDirectory(&mut self, value: Option<PathBuf>) {
        self.directory = value
    }
    pub fn getEnvironment(&self) -> Option<&BTreeMap<String, String>> {
        self.environment.as_ref()
    }
    pub fn setEnvironment(&mut self, value: Option<BTreeMap<String, String>>) {
        self.environment = value
    }
    pub fn getStdinSettings(&mut self) -> &mut InputStreamSettings {
        &mut self.stdinSettings
    }
    pub fn getStdoutSettings(&mut self) -> &mut OutputStreamSettings {
        &mut self.stdoutSettings
    }
    pub fn getStderrSettings(&mut self) -> &mut OutputStreamSettings {
        &mut self.stderrSettings
    }
}
