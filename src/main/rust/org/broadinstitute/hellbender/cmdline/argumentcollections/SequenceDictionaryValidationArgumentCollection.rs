//! SequenceDictionaryValidationArgumentCollection and its nested classes in GATK 4.7.0.0.
#![allow(non_snake_case)]
pub trait SequenceDictionaryValidationArgumentCollection {
    fn performSequenceDictionaryValidation(&self) -> bool;
}

/// GATKTool's default argument collection.
#[derive(Clone, Copy, Default)]
pub struct StandardValidationCollection {
    pub(crate) disableSequenceDictionaryValidation: bool,
}

impl SequenceDictionaryValidationArgumentCollection for StandardValidationCollection {
    fn performSequenceDictionaryValidation(&self) -> bool {
        !self.disableSequenceDictionaryValidation
    }
}

/// Used by upstream tools that always skip validation.
pub struct NoValidationCollection;

impl SequenceDictionaryValidationArgumentCollection for NoValidationCollection {
    fn performSequenceDictionaryValidation(&self) -> bool {
        false
    }
}
