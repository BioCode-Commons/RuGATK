//! TableFeature retains input order and uses the first matching column name.
use crate::{
    failure::{Failure, HtsResult},
    feature_codec::illegal,
    simple_interval::SimpleInterval,
};
use std::fmt;

pub struct TableFeature<'a> {
    values: Vec<&'a str>,
    keys: &'a [String],
    position: SimpleInterval,
}
impl<'a> TableFeature<'a> {
    pub fn new(position: SimpleInterval, values: Vec<&'a str>, keys: &'a [String]) -> Self {
        Self {
            position,
            values,
            keys,
        }
    }
    pub fn getContig(&self) -> &str {
        self.position.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.position.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.position.getEnd()
    }
    pub fn columnCount(&self) -> usize {
        self.values.len()
    }
    fn checked(&self, column: i32, end: bool) -> HtsResult<usize> {
        if column < 0 {
            return Err(illegal(format!("Requested a negative column: {column}")));
        }
        let n = column as usize;
        if n > self.columnCount() || (!end && n == self.columnCount()) {
            return Err(illegal(format!(
                "We only have {} columns, the requested column = {column}",
                self.columnCount()
            )));
        }
        Ok(n)
    }
    pub fn getValue(&self, column: i32) -> HtsResult<&'a str> {
        Ok(self.values[self.checked(column, false)?])
    }
    pub fn get(&self, name: &str) -> HtsResult<&'a str> {
        let i = self
            .keys
            .iter()
            .position(|k| k == name)
            .ok_or_else(|| illegal(format!("We don't have a column named {name}")))?;
        self.values.get(i).copied().ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",self.columnCount())))
    }
    pub fn getLocation(&self) -> &SimpleInterval {
        &self.position
    }
    pub fn getAllValues(&self) -> &[&'a str] {
        &self.values
    }
    pub fn getValuesTo(&self, end: i32) -> HtsResult<&[&'a str]> {
        Ok(&self.values[..self.checked(end, true)?])
    }
    pub fn getHeader(&self) -> &[String] {
        self.keys
    }
}
impl fmt::Display for TableFeature<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}\t{}", self.position, self.values.join("\t"))
    }
}
