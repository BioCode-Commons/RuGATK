#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    stream_location::StreamLocation,
};
use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
};
#[derive(Default)]
pub struct OutputStreamSettings {
    streamLocations: BTreeSet<StreamLocation>,
    bufferSize: i32,
    outputFile: Option<PathBuf>,
    appendFile: bool,
}
impl OutputStreamSettings {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn getStreamLocations(&self) -> &BTreeSet<StreamLocation> {
        &self.streamLocations
    }
    pub fn getBufferSize(&self) -> i32 {
        self.bufferSize
    }
    pub fn setBufferSize(&mut self, bufferSize: i32) {
        self.streamLocations.insert(StreamLocation::Buffer);
        self.bufferSize = bufferSize;
    }
    pub fn getOutputFile(&self) -> Option<&Path> {
        self.outputFile.as_deref()
    }
    pub fn isAppendFile(&self) -> bool {
        self.appendFile
    }
    pub fn setOutputFile<'a>(&mut self, outputFile: impl Into<Option<&'a Path>>) -> HtsResult<()> {
        self.setOutputFileWithAppend(outputFile, false)
    }
    pub fn setOutputFileWithAppend<'a>(
        &mut self,
        outputFile: impl Into<Option<&'a Path>>,
        append: bool,
    ) -> HtsResult<()> {
        let f = outputFile.into().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: outputFile cannot be null".into(),
            )
        })?;
        self.streamLocations.insert(StreamLocation::File);
        self.outputFile = Some(f.to_owned());
        self.appendFile = append;
        Ok(())
    }
    pub fn printStandard(&mut self, print: bool) {
        if print {
            self.streamLocations.insert(StreamLocation::Standard);
        } else {
            self.streamLocations.remove(&StreamLocation::Standard);
        }
    }
}
