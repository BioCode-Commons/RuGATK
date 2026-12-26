//! Annotation names and their declared value type determine key equality.
#![allow(non_snake_case)]
use crate::{
    annotation_map::AnnotationValue, copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnnotationValueType {
    Integer,
    Long,
    Double,
    String,
}

#[derive(Clone, Copy, Debug)]
pub struct AnnotationKey {
    name: &'static str,
    clazz: AnnotationValueType,
    validateValue: fn(&AnnotationValue) -> bool,
}

impl AnnotationKey {
    pub const fn new(
        name: &'static str,
        clazz: AnnotationValueType,
        validateValue: fn(&AnnotationValue) -> bool,
    ) -> Self {
        assert!(!name.is_empty(), "Annotation name cannot be empty.");
        Self {
            name,
            clazz,
            validateValue,
        }
    }

    pub const fn getName(&self) -> &'static str {
        self.name
    }
    pub const fn getType(&self) -> AnnotationValueType {
        self.clazz
    }

    pub fn validate(&self, value: AnnotationValue) -> HtsResult<AnnotationValue> {
        if self.clazz != value.getType() || !(self.validateValue)(&value) {
            return Err(illegalArgument(format!(
                "Invalid value {value} for annotation {}.",
                self.name
            )));
        }
        Ok(value)
    }
}

impl PartialEq for AnnotationKey {
    fn eq(&self, that: &Self) -> bool {
        self.name == that.name && self.clazz == that.clazz
    }
}
impl Eq for AnnotationKey {}
