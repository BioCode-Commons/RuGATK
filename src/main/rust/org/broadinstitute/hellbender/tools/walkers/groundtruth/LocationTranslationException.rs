//! GroundTruthReadsBuilder skips collapsed intervals but propagates other errors.
#![allow(non_snake_case)]

use crate::failure::Failure;
use std::{error::Error, fmt};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocationTranslationException {
    message: String,
}

impl LocationTranslationException {
    pub fn new(message: String) -> Self {
        Self { message }
    }

    pub fn getMessage(&self) -> &str {
        &self.message
    }
}

impl fmt::Display for LocationTranslationException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "org.broadinstitute.hellbender.tools.walkers.groundtruth.LocationTranslationException: {}",
            self.message
        )
    }
}

impl Error for LocationTranslationException {}

#[derive(Debug)]
pub enum TranslationError {
    Location(LocationTranslationException),
    Other(Failure),
}

impl From<Failure> for TranslationError {
    fn from(error: Failure) -> Self {
        Self::Other(error)
    }
}

impl From<TranslationError> for Failure {
    fn from(error: TranslationError) -> Self {
        match error {
            TranslationError::Location(e) => Failure(3, e.to_string()),
            TranslationError::Other(e) => e,
        }
    }
}
