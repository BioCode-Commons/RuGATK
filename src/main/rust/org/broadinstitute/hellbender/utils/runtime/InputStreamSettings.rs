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
pub struct InputStreamSettings {
    streamLocations: BTreeSet<StreamLocation>,
    inputBuffer: Option<Vec<u8>>,
    inputFile: Option<PathBuf>,
}
impl InputStreamSettings {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn getStreamLocations(&self) -> &BTreeSet<StreamLocation> {
        &self.streamLocations
    }
    pub fn getInputBuffer(&self) -> Option<&[u8]> {
        self.inputBuffer.as_deref()
    }
    pub fn setInputBuffer<'a>(&mut self, inputBuffer: impl Into<Option<&'a str>>) -> HtsResult<()> {
        let data = inputBuffer.into().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: inputBuffer cannot be null".into(),
            )
        })?;
        self.streamLocations.insert(StreamLocation::Buffer);
        self.inputBuffer = Some(data.as_bytes().to_vec());
        Ok(())
    }
    pub fn getInputFile(&self) -> Option<&Path> {
        self.inputFile.as_deref()
    }
    pub fn setInputFile<'a>(&mut self, inputFile: impl Into<Option<&'a Path>>) -> HtsResult<()> {
        let f = inputFile.into().ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: inputFile cannot be null".into(),
            )
        })?;
        self.streamLocations.insert(StreamLocation::File);
        self.inputFile = Some(f.to_owned());
        Ok(())
    }
}
