//! Immutable annotations, preserving input order when iterating over keys.
#![allow(non_snake_case)]
use crate::{
    annotation_key::{AnnotationKey, AnnotationValueType},
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
};
use std::fmt;

#[derive(Clone, Debug)]
pub enum AnnotationValue {
    Integer(i32),
    Long(i64),
    Double(f64),
    String(String),
}

impl AnnotationValue {
    pub fn getType(&self) -> AnnotationValueType {
        match self {
            Self::Integer(_) => AnnotationValueType::Integer,
            Self::Long(_) => AnnotationValueType::Long,
            Self::Double(_) => AnnotationValueType::Double,
            Self::String(_) => AnnotationValueType::String,
        }
    }
}

impl PartialEq for AnnotationValue {
    fn eq(&self, that: &Self) -> bool {
        match (self, that) {
            (Self::Integer(x), Self::Integer(y)) => x == y,
            (Self::Long(x), Self::Long(y)) => x == y,
            // Double.equals compares signed zeros separately and canonicalizes NaNs.
            (Self::Double(x), Self::Double(y)) => {
                x.to_bits() == y.to_bits() || x.is_nan() && y.is_nan()
            }
            (Self::String(x), Self::String(y)) => x == y,
            _ => false,
        }
    }
}
impl Eq for AnnotationValue {}

impl fmt::Display for AnnotationValue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Integer(x) => x.fmt(f),
            Self::Long(x) => x.fmt(f),
            Self::Double(x) => f.write_str(&rupicard_jdk::java::lang::double::toString(*x)),
            Self::String(x) => f.write_str(x),
        }
    }
}

#[derive(Clone, Debug)]
pub struct AnnotationMap {
    annotationMap: Vec<(AnnotationKey, AnnotationValue)>,
}

impl AnnotationMap {
    pub fn new(annotations: Vec<(AnnotationKey, AnnotationValue)>) -> HtsResult<Self> {
        if annotations.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        for (i, (key, value)) in annotations.iter().enumerate() {
            if annotations[..i].iter().any(|(other, _)| other == key) {
                return Err(illegalArgument(format!(
                    "Duplicate annotation {}.",
                    key.getName()
                )));
            }
            if key.getType() != value.getType() {
                return Err(illegalArgument(format!(
                    "Wrong type for annotation {}.",
                    key.getName()
                )));
            }
        }
        Ok(Self {
            annotationMap: annotations,
        })
    }

    pub fn getKeys(&self) -> Vec<AnnotationKey> {
        self.annotationMap.iter().map(|(k, _)| *k).collect()
    }

    pub fn getValue(&self, key: AnnotationKey) -> HtsResult<&AnnotationValue> {
        self.annotationMap
            .iter()
            .find(|(k, _)| *k == key)
            .map(|(_, v)| v)
            .ok_or_else(|| {
                illegalArgument(format!(
                    "Annotation {} not contained in AnnotationMap.",
                    key.getName()
                ))
            })
    }

    pub(crate) fn entries(&self) -> &[(AnnotationKey, AnnotationValue)] {
        &self.annotationMap
    }
}

impl PartialEq for AnnotationMap {
    fn eq(&self, that: &Self) -> bool {
        self.annotationMap.len() == that.annotationMap.len()
            && self
                .annotationMap
                .iter()
                .all(|e| that.annotationMap.contains(e))
    }
}
impl Eq for AnnotationMap {}
