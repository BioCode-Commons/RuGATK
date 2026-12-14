//! The named string, long and double setters used when writing a GATK TSV record.
use crate::reference_types::{Failure, HtsResult};
use jni::{objects::JString, JNIEnv};
pub(crate) struct DataLine<'a> {
    columns: &'a crate::table_column_collection::TableColumnCollection<'a>,
    values: Vec<Option<String>>,
}
impl<'a> DataLine<'a> {
    pub(crate) fn new(columns: &'a crate::table_column_collection::TableColumnCollection<'a>) -> Self {
        Self {
            columns,
            values: vec![None; columns.columnCount() as usize],
        }
    }
    pub(crate) fn set(&mut self, name: &str, value: String) -> HtsResult<()> {
        let index = self.columns.indexOf(name);
        if index < 0 {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: there is no such column: {name}")));
        }
        let index = index as usize;
        if index == 0 && value.starts_with(crate::table_utils::COMMENT_PREFIX) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: the value of the first column cannot start with the comment prefix: #".into()));
        }
        self.values[index] = Some(value);
        Ok(())
    }
    pub(crate) fn set_long(&mut self, name: &str, value: i64) -> HtsResult<()> {
        self.set(name, value.to_string())
    }
    pub(crate) fn set_double(&mut self, env: &mut JNIEnv, name: &str, value: f64) -> HtsResult<()> {
        let string = env
            .call_static_method(
                "java/lang/Double",
                "toString",
                "(D)Ljava/lang/String;",
                &[value.into()],
            )?
            .l()?;
        let string = JString::from(string);
        let formatted: String = env.get_string(&string)?.into();
        self.set(name, formatted)
    }
    pub(crate) fn unpack(&self) -> HtsResult<Vec<&str>> {
        self.values.iter().enumerate().map(|(i,value)| value.as_deref().ok_or_else(|| Failure(3,
            format!("java.lang.IllegalStateException: some data line value remains undefined: e.g. column '{}' index {i}", self.columns.names()[i])))).collect()
    }
}
