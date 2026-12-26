#![allow(non_snake_case)]
use crate::{
    annotation_map::AnnotationMap,
    simple_interval::{Locatable, SimpleInterval},
};
use std::fmt;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AnnotatedInterval {
    interval: SimpleInterval,
    annotationMap: AnnotationMap,
}

impl AnnotatedInterval {
    pub fn new(interval: SimpleInterval, annotationMap: AnnotationMap) -> Self {
        Self {
            interval,
            annotationMap,
        }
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
    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getAnnotationMap(&self) -> &AnnotationMap {
        &self.annotationMap
    }
}

impl Locatable for AnnotatedInterval {
    fn getContig(&self) -> Option<&str> {
        Some(self.getContig())
    }
    fn getStart(&self) -> i32 {
        self.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getEnd()
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        Locatable::contains(&self.interval, other)
    }
}

impl fmt::Display for AnnotatedInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "AnnotatedInterval{{interval={}, annotationMap={:?}}}",
            self.interval, self.annotationMap
        )
    }
}
