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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const disableSequenceDictionaryValidation: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "disable-sequence-dictionary-validation",
        short: "disable-sequence-dictionary-validation",
        kind: "Boolean",
        cardinality: crate::command_line_program::Cardinality::Bool,
        doc: "If specified, do not check the sequence dictionaries from our inputs for compatibility. Use at your own risk!",
    };
