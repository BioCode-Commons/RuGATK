//! Ordered TSV column names and their indexes for GATK string-column writers.
#![allow(non_snake_case)]
pub use crate::failure::DetailedFailure as ColumnError;
use crate::failure::{Failure, HtsResult};
use std::{borrow::Cow, collections::HashMap};

fn site(method: &'static str, line: i32, error: Failure) -> Failure {
    crate::table_utils::atFrame(error, "TableColumnCollection", method, line)
}
pub(crate) fn valid_index(index: i32, length: i32) -> HtsResult<i32> {
    crate::utils::validIndex(index,length).map_err(|e| {
        let crate::sample_list::SampleListError::IllegalArgumentException(message) = e else {
            unreachable!("validIndex only throws IllegalArgumentException");
        };
        let line = if index < 0 { 771 } else { 773 };
        Failure(3, format!("java.lang.IllegalArgumentException: {message}\n\tat org.broadinstitute.hellbender.utils.Utils.validIndex(Utils.java:{line})"))
    })
}

pub struct TableColumnCollection<'a> {
    names: Cow<'a, [&'a str]>,
    index_by_name: HashMap<&'a str, usize>,
}

impl<'a> TableColumnCollection<'a> {
    pub fn new(names: &'a [&'a str]) -> Result<Self, ColumnError> {
        Self::fromNames(names).map_err(|error| site("<init>", 58, error))
    }

    /// Validate the supplied names at the factory call site. The borrowed
    /// slice cannot change, so validation and indexing need only one pass.
    pub fn make(columnNames: &'a [&'a str]) -> Result<Self, ColumnError> {
        Self::fromNames(columnNames).map_err(|error| site("make", 115, error))
    }

    fn fromNames(names: &'a [&'a str]) -> HtsResult<Self> {
        Ok(Self {
            names: Cow::Borrowed(names),
            index_by_name: Self::checkNames(names)?,
        })
    }

    // The reader has already checked the header. Reconstruct its order by
    // column index while borrowing the actual strings from the header map.
    pub(crate) fn fromIndex(index: &'a HashMap<String, usize>) -> Self {
        let mut names = vec![""; index.len()];
        let mut index_by_name = HashMap::with_capacity(index.len());
        for (name, &i) in index {
            names[i] = name.as_str();
            index_by_name.insert(name.as_str(), i);
        }
        Self { names: Cow::Owned(names), index_by_name }
    }

    fn checkNames(names: &'a [&'a str]) -> HtsResult<HashMap<&'a str, usize>> {
        let Some(first) = names.first() else {
            return Err(site("checkNames", 332, Failure(
                    3,
                    "java.lang.IllegalArgumentException: there must be at least one column".into(),
                )));
        };
        let mut index_by_name = HashMap::with_capacity(names.len());
        for (index, &name) in names.iter().enumerate() {
            if index_by_name.insert(name, index).is_some() {
                return Err(site("checkNames", 338, Failure(
                    3, format!("java.lang.IllegalArgumentException: more than one column have the same name: {name}"),
                )));
            }
        }
        if first.starts_with(crate::table_utils::COMMENT_PREFIX) {
            return Err(site("checkNames", 342, Failure(
                3, "java.lang.IllegalArgumentException: the first column name cannot start with the comment prefix".into(),
            )));
        }
        Ok(index_by_name)
    }

    pub fn names(&self) -> &[&str] {
        self.names.as_ref()
    }

    pub fn nameAt(&self, index: i32) -> Result<&str, ColumnError> {
        let position = valid_index(index, self.columnCount())
            .map_err(|e| site("nameAt", 139, e))?;
        Ok(self.names[position as usize])
    }

    pub fn indexOf(&self, name: &str) -> i32 {
        self.index_by_name
            .get(name)
            .map_or(-1, |&index| index as i32)
    }

    pub fn contains(&self, name: &str) -> bool {
        self.index_by_name.contains_key(name)
    }

    pub fn containsAll(&self, names: &[&str]) -> bool {
        names.iter().all(|name| self.contains(name))
    }

    pub fn containsExactly(&self, names: &[&str]) -> bool {
        self.containsAll(names) && self.names.len() == names.len()
    }

    pub fn matches(&self, index: i32, name: &str) -> Result<bool, ColumnError> {
        if index >= self.columnCount() {
            return Ok(false);
        }
        let index = valid_index(index, self.columnCount())
            .map_err(|e| site("matches", 219, e))?;
        Ok(self.names[index as usize] == name)
    }

    /// Match a consecutive run in order. An empty run can also start just
    /// past the final column, but a larger offset is an invalid index.
    pub fn matchesAll(&self, offset: i32, names: &[&str]) -> Result<bool, ColumnError> {
        let start = valid_index(offset, self.columnCount().wrapping_add(1))
            .map_err(|error| site("matchesAll", 233, error))?;
        Ok(self.names[start as usize..].starts_with(names))
    }

    /// Require the same number of columns and the same order.
    pub fn matchesExactly(&self, names: &[&str]) -> bool {
        self.names.as_ref() == names
    }

    pub fn columnCount(&self) -> i32 {
        self.names.len() as i32
    }

    pub fn equals(&self, other: &Self) -> bool {
        // checkNames enforces uniqueness, so an equal ordered list also has the same name-to-index map.
        self.names == other.names
    }

    pub fn hashCode(&self) -> i32 {
        let mut list_hash = 1_i32;
        let mut map_hash = 0_i32;
        for (index, name) in self.names.iter().enumerate() {
            let string_hash = name.encode_utf16().fold(0_i32, |h, unit| {
                h.wrapping_mul(31).wrapping_add(i32::from(unit))
            });
            list_hash = list_hash.wrapping_mul(31).wrapping_add(string_hash);
            map_hash = map_hash.wrapping_add(string_hash ^ index as i32);
        }
        list_hash.wrapping_mul(31).wrapping_add(map_hash)
    }
}
