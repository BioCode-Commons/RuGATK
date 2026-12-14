//! Ordered TSV column names and their indexes for GATK string-column writers.
#![allow(non_snake_case)]
use crate::java_stack_trace::Site;
fn site(method: &'static str, line: i32) -> Site {
    Site::new("org.broadinstitute.hellbender.utils.tsv.TableColumnCollection",method,"TableColumnCollection.java",line)
}
fn valid_index(index: i32, length: i32) -> HtsResult<i32> {
    crate::utils::validIndex(index,length).map_err(|e| {
        let crate::sample_list::SampleListError::IllegalArgumentException(message) = e else {
            unreachable!("validIndex only throws IllegalArgumentException");
        };
        Site::new("org.broadinstitute.hellbender.utils.Utils","validIndex","Utils.java",if index < 0 {771} else {773})
            .native(Failure(3,format!("java.lang.IllegalArgumentException: {message}")))
    })
}
pub use crate::reference_types::DetailedFailure as ColumnError;
use crate::reference_types::{Failure, HtsResult};
use std::collections::HashMap;

pub struct TableColumnCollection<'a> {
    names: &'a [&'a str],
    index_by_name: HashMap<&'a str, usize>,
}

impl<'a> TableColumnCollection<'a> {
    pub fn new(names: &'a [&'a str]) -> Result<Self, ColumnError> {
        let index_by_name = Self::checkNames(names)
            .map_err(|error| site("<init>", 58).native(error))?;
        Ok(Self {
            names,
            index_by_name,
        })
    }

    fn checkNames(names: &'a [&'a str]) -> HtsResult<HashMap<&'a str, usize>> {
        let Some(first) = names.first() else {
            return Err(site("checkNames", 332)
                .native(Failure(
                    3,
                    "java.lang.IllegalArgumentException: there must be at least one column".into(),
                )));
        };
        let mut index_by_name = HashMap::with_capacity(names.len());
        for (index, &name) in names.iter().enumerate() {
            if index_by_name.insert(name, index).is_some() {
                return Err(site("checkNames", 338).native(Failure(
                    3, format!("java.lang.IllegalArgumentException: more than one column have the same name: {name}"),
                )));
            }
        }
        if first.starts_with(crate::table_utils::COMMENT_PREFIX) {
            return Err(site("checkNames", 342).native(Failure(
                3, "java.lang.IllegalArgumentException: the first column name cannot start with the comment prefix".into(),
            )));
        }
        Ok(index_by_name)
    }

    pub fn names(&self) -> &[&str] {
        self.names
    }

    pub fn nameAt(&self, index: i32) -> Result<&str, ColumnError> {
        let position = valid_index(index, self.columnCount())
            .map_err(|e| site("nameAt", 139).native(e))?;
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
            .map_err(|e| site("matches", 219).native(e))?;
        Ok(self.names[index as usize] == name)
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
