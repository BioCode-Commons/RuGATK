use super::{Failure, Result};
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct TableReference {
    pub tableProject: String,
    pub tableDataset: String,
    pub tableName: String,
    pub fields: Arc<[String]>,
}

impl TableReference {
    pub fn new(fullyQualifiedTableName: &str, fields: &[String]) -> Result<Self> {
        // String.split("\\.") discards all trailing empty strings except for
        // empty input, where the delimiter did not match at all.
        let mut vals: Vec<_> = fullyQualifiedTableName.split('.').collect();
        if !fullyQualifiedTableName.is_empty() {
            while vals.last() == Some(&"") { vals.pop(); }
        }
        if vals.len() != 3 {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: Fully Qualified Table should be PROJECT.DATASET.TABLENAME, but only {} values were found in {fullyQualifiedTableName}.",
                vals.len()
            )));
        }
        if vals.iter().any(|s| s.is_empty()) {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: Fully Qualified Table should be PROJECT.DATASET.TABLENAME, but some values not found in {fullyQualifiedTableName}."
            )));
        }
        Ok(Self::fromParts(vals[0], vals[1], vals[2], fields))
    }

    // TableReference(String project, String dataset, String tableName, List<String> fields)
    pub fn fromParts(project: &str, dataset: &str, tableName: &str, fields: &[String]) -> Self {
        Self {
            tableProject: project.to_owned(),
            tableDataset: dataset.to_owned(),
            tableName: tableName.to_owned(),
            fields: fields.into(),
        }
    }

    pub fn getFQTableName(&self) -> String {
        format!("{}.{}.{}", self.tableProject, self.tableDataset, self.tableName)
    }
}
