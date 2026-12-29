//! A borrowed TSV input row and a writable row with the upstream DataLine setters.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    table_column_collection::{valid_index, TableColumnCollection},
    table_reader_native::formatException,
    table_utils::COMMENT_PREFIX,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr, math::round_f64};
use ruhtsjdk::htsjdk::samtools::util::FormatUtil;
use std::{borrow::Cow, collections::HashMap, path::Path};

// TableReader borrows the input buffer and header index for each record.
pub struct ReadDataLine<'a> {
    columns: &'a HashMap<String, usize>,
    fields: &'a [Cow<'a, str>],
    source: Option<&'a Path>,
    number: Option<i32>,
}

impl<'a> ReadDataLine<'a> {
    pub(crate) fn new(
        columns: &'a HashMap<String, usize>,
        fields: &'a [Cow<'a, str>],
        source: Option<&'a Path>,
        number: Option<i32>,
    ) -> Self {
        Self { columns, fields, source, number }
    }

    pub fn getLineNumber(&self) -> i64 {
        self.number.map_or(-1, i64::from)
    }

    /// Borrow the parsed fields in file order for positional record decoders.
    pub(crate) fn withValues<T>(&self, visit: impl FnOnce(&[&str]) -> T) -> T {
        let mut refs = [""; 8];
        if self.fields.len() <= refs.len() {
            for (slot, field) in refs.iter_mut().zip(self.fields) {
                *slot = field.as_ref();
            }
            visit(&refs[..self.fields.len()])
        } else {
            let fields: Vec<&str> = self.fields.iter().map(|field| field.as_ref()).collect();
            visit(&fields)
        }
    }

    pub fn columns(&self) -> TableColumnCollection<'_> {
        TableColumnCollection::fromIndex(self.columns)
    }

    pub fn get(&self, key: &str) -> HtsResult<&str> {
        let index = self.columns.get(key).ok_or_else(||
            exception("java.lang.IllegalArgumentException", format!("there is no such column: {key}")))?;
        Ok(&self.fields[*index])
    }

    pub fn getOrDefault<'b>(&'b self, key: &str, default: &'b str) -> &'b str {
        self.columns.get(key).map_or(default, |&i| self.fields[i].as_ref())
    }

    pub fn getInt(&self, key: &str) -> HtsResult<i32> {
        let raw = self.get(key)?;
        parseInt(&JStr::from(raw)).map_err(|_| formatException(self.source, self.number,
            &format!("expected int value for column {key} but found {raw}")))
    }

    pub fn getDouble(&self, key: &str) -> HtsResult<f64> {
        let raw = self.get(key)?;
        // DataLine uses "int" in the diagnostic for doubles too.
        double::parseDouble(&JStr::from(raw)).map_err(|_| formatException(self.source, self.number,
            &format!("expected int value for column {key} but found {raw}")))
    }

    pub fn getLong(&self, key: &str) -> HtsResult<i64> {
        let raw = self.get(key)?;
        FormatUtil::new().parseLong(raw).map_err(|_| formatException(self.source, self.number,
            &format!("expected long value for column {key} but found {raw}")))
    }

    pub fn getBoolean(&self, key: &str) -> HtsResult<bool> {
        match self.get(key)? {
            "true" => Ok(true),
            "false" => Ok(false),
            raw => Err(formatException(self.source, self.number, &format!(
                "Boolean value must be 'true' or 'false' (case sensitive) for column {key} but found {raw}"
            ))),
        }
    }
}

pub struct DataLine<'a> {
    columns: &'a TableColumnCollection<'a>,
    values: Vec<Option<String>>,
    nextIndex: usize,
    lineNumber: i64,
}

impl<'a> DataLine<'a> {
    pub fn new(lineNumber: i64, columns: &'a TableColumnCollection<'a>) -> Self {
        Self {
            columns,
            values: vec![None; columns.names().len()],
            nextIndex: 0,
            lineNumber,
        }
    }

    pub fn columns(&self) -> &TableColumnCollection<'a> {
        self.columns
    }

    pub fn getLineNumber(&self) -> i64 {
        self.lineNumber
    }

    fn columnIndex(&self, name: &str) -> HtsResult<usize> {
        usize::try_from(self.columns.indexOf(name)).map_err(|_| {
            Failure(3, format!("java.lang.IllegalArgumentException: there is no such column: {name}"))
        })
    }

    pub fn set(&mut self, name: &str, value: String) -> HtsResult<()> {
        let index = self.columnIndex(name)?;
        if index == 0 && value.starts_with(COMMENT_PREFIX) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: the value of the first column cannot start with the comment prefix: #".into()));
        }
        self.values[index] = Some(value);
        Ok(())
    }

    pub fn set_long(&mut self, name: &str, value: i64) -> HtsResult<()> {
        self.set(name, value.to_string())
    }

    pub fn set_double(&mut self, name: &str, value: f64) -> HtsResult<()> {
        // set(int, double) ends with Double.toString even for integral values.
        self.set(name, double::toString(value))
    }

    pub fn set_boolean(&mut self, name: &str, value: bool) -> HtsResult<()> {
        self.set(name, value.to_string())
    }

    pub fn setAll(&mut self, values: &[Option<String>]) -> HtsResult<()> {
        if values.len() != self.values.len() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: the input value length must be equal to the total number of columns ".into()));
        }
        if values[0].as_deref().is_some_and(|v| v.starts_with(COMMENT_PREFIX)) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: first column value cannot start as a comment: #".into()));
        }
        self.values.clone_from_slice(values);
        Ok(())
    }

    pub fn seek(&mut self, index: i32) -> HtsResult<()> {
        self.nextIndex = valid_index(index, self.columns.columnCount() + 1)? as usize;
        Ok(())
    }

    pub fn seek_name(&mut self, name: &str) -> HtsResult<()> {
        self.nextIndex = self.columnIndex(name)?;
        Ok(())
    }

    pub fn append(&mut self, value: String) -> HtsResult<()> {
        let slot = self.values.get_mut(self.nextIndex).ok_or_else(|| {
            Failure(3, "java.lang.IllegalStateException: gone beyond of the end of the data-line".into())
        })?;
        *slot = Some(value);
        self.nextIndex += 1;
        Ok(())
    }

    pub fn append_double(&mut self, value: f64) -> HtsResult<()> {
        // Unlike set, append omits the decimal suffix for integral values.
        let rounded = round_f64(value);
        self.append(if rounded as f64 == value {
            rounded.to_string()
        } else {
            double::toString(value)
        })
    }

    pub fn unpack(&self) -> HtsResult<Vec<&str>> {
        self.values.iter().enumerate().map(|(i, value)| value.as_deref().ok_or_else(|| {
            Failure(3, format!("java.lang.IllegalStateException: some data line value remains undefined: e.g. column '{}' index {i}", self.columns.names()[i]))
        })).collect()
    }
}
