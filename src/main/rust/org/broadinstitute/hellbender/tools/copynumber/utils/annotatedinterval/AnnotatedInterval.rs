//! Annotated intervals with arbitrary string columns in Java String order.
#![allow(non_snake_case)]
use crate::simple_interval::SimpleInterval;
use rupicard_jdk::java::lang::j_str::JStr;
use std::{collections::BTreeMap, fmt};

pub type Annotations = BTreeMap<JStr, String>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AnnotatedInterval {
    interval: SimpleInterval,
    annotations: Annotations,
}

impl AnnotatedInterval {
    pub fn new(interval: SimpleInterval, annotations: Annotations) -> Self {
        Self {
            interval,
            annotations,
        }
    }
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub fn getAnnotationValue(&self, name: &JStr) -> Option<&str> {
        self.annotations.get(name).map(String::as_str)
    }
    pub fn getAnnotationValueOrDefault<'a>(
        &'a self,
        name: &JStr,
        fallback: Option<&'a str>,
    ) -> Option<&'a str> {
        self.getAnnotationValue(name).or(fallback)
    }
    pub fn getAnnotations(&self) -> &Annotations {
        &self.annotations
    }
    pub fn hasAnnotation(&self, name: &JStr) -> bool {
        self.annotations.contains_key(name)
    }
    pub fn hashCode(&self) -> i32 {
        let hash = self.annotations.iter().fold(0i32, |sum, (k, v)| {
            sum.wrapping_add(k.hashCode() ^ JStr::from(v.as_str()).hashCode())
        });
        self.interval.hashCode().wrapping_mul(31).wrapping_add(hash)
    }
}

impl ruhtsjdk::htsjdk::samtools::util::Locatable for AnnotatedInterval {
    fn getContig(&self) -> Option<&str> {
        Some(self.getContig())
    }
    fn getStart(&self) -> i32 {
        self.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getEnd()
    }
}

impl fmt::Display for AnnotatedInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "AnnotatedInterval{{interval={}, annotations={{",
            self.interval
        )?;
        for (i, (k, v)) in self.annotations.iter().enumerate() {
            if i != 0 {
                write!(f, ", ")?;
            }
            write!(f, "{k}={v}")?;
        }
        write!(f, "}}}}")
    }
}
