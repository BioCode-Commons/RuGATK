//! GVS query orchestration, result formatting and storage iteration.
//! Callers supply the cloud SDK operations. No default credentials, network
//! client or query execution are installed by registering this module.
#![allow(non_snake_case)]

use crate::failure::Failure;
use std::collections::BTreeMap;
use std::error::Error;

#[path = "TableReference.rs"]
mod reference;
#[path = "BigQueryResultAndStatistics.rs"]
mod query_result;
#[path = "GATKAvroReader.rs"]
mod avro;
#[path = "StorageAPIAvroReader.rs"]
mod storage;
#[path = "StorageAPIAvroReaderAndBigQueryStatistics.rs"]
mod storage_result;
pub use avro::GATKAvroReader;
pub use query_result::BigQueryResultAndStatistics;
pub use reference::TableReference;
pub use storage::{BigQueryReadClient, CreateReadSessionRequest, ReadSession, StorageAPIAvroReader};
pub use storage_result::StorageAPIAvroReaderAndBigQueryStatistics;

pub type Result<T> = std::result::Result<T, Failure>;
pub type Labels = BTreeMap<String, String>;

fn gatk(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))
}

/// A primitive is the SDK's string form, including for numeric fields.
/// FieldValue.fromPb uses a FieldValueList for repeated and record cells.
#[derive(Clone, Debug)]
pub enum FieldValue {
    Primitive(Option<String>),
    Repeated(Vec<FieldValue>),
    Record(Vec<FieldValue>),
}

impl FieldValue {
    fn getStringValue(&self) -> Result<&str> {
        match self {
            Self::Primitive(Some(text)) => Ok(text),
            Self::Primitive(None) => Err(Failure(3, "java.lang.NullPointerException".into())),
            _ => Err(Failure(3, "java.lang.ClassCastException".into())),
        }
    }

    fn firstValue(&self) -> Result<&str> {
        match self {
            Self::Primitive(_) => self.getStringValue(),
            Self::Repeated(items) | Self::Record(items) => items.first()
                .ok_or_else(|| Failure(3, "java.lang.IndexOutOfBoundsException".into()))?
                .getStringValue(),
        }
    }
}

pub struct TableResult {
    pub schema: Vec<String>,
    pub rows: Vec<Vec<FieldValue>>,
}

struct ColumnLayout {
    widths: Vec<usize>,
    rowsAllPrimitive: bool,
}

fn calculateColumnWidths(result: &TableResult) -> Result<ColumnLayout> {
    let mut widths = result.schema.iter().map(|s| s.encode_utf16().count()).collect::<Vec<_>>();
    let mut rowsAllPrimitive = true;
    // Resolve widths and row mode together so neither operation re-fetches
    // pages. Like String.length(), all offsets count UTF-16 code units.
    for row in &result.rows {
        if row.len() > widths.len() {
            return Err(Failure(3, "java.lang.IndexOutOfBoundsException".into()));
        }
        for (width, cell) in widths.iter_mut().zip(row) {
            match cell {
                FieldValue::Primitive(None) => {}
                FieldValue::Primitive(Some(value)) => *width = (*width).max(value.encode_utf16().count()),
                FieldValue::Repeated(values) | FieldValue::Record(values) => {
                    rowsAllPrimitive = false;
                    for item in values {
                        *width = (*width).max(item.firstValue()?.encode_utf16().count());
                    }
                }
            }
        }
    }
    Ok(ColumnLayout { widths, rowsAllPrimitive })
}

fn column(out: &mut String, text: &str, width: usize) {
    out.push(' ');
    out.push_str(text);
    let padding = width.saturating_sub(text.encode_utf16().count());
    out.extend(std::iter::repeat_n(' ', padding));
    out.push_str(" |");
}

fn addHeaderToStringBuilder(out: &mut String, fields: &[String], widths: &[usize], line: &str) {
    out.push_str(line);
    out.push_str("\n|");
    for (name, &width) in fields.iter().zip(widths) { column(out, name, width); }
    out.push('\n');
    out.push_str(line);
    out.push('\n');
}

fn addPrimitiveRowToStringBuilder(out: &mut String, row: &[FieldValue], widths: &[usize]) -> Result<()> {
    out.push('|');
    for (value, &width) in row.iter().zip(widths) {
        column(out, value.getStringValue()?, width);
    }
    Ok(())
}

fn addComplexRowToStringBuilder(out: &mut String, row: &[FieldValue], widths: &[usize]) -> Result<()> {
    let count = row.iter().map(|value| match value {
        FieldValue::Primitive(_) => 1,
        FieldValue::Record(items) | FieldValue::Repeated(items) => items.len(),
    }).max().unwrap_or(1).max(1);
    for index in 0..count {
        out.push('|');
        for (value, &width) in row.iter().zip(widths) {
            let text = match value {
                FieldValue::Primitive(Some(text)) if index == 0 => text.as_str(),
                FieldValue::Primitive(_) => "",
                FieldValue::Record(items) | FieldValue::Repeated(items) =>
                    items.get(index).map(FieldValue::firstValue).transpose()?.unwrap_or(""),
            };
            column(out, text, width);
        }
        out.push('\n');
    }
    Ok(())
}

pub fn getResultDataPrettyString(result: &TableResult) -> Result<String> {
    let ColumnLayout { widths, rowsAllPrimitive } = calculateColumnWidths(result)?;
    let mut line = String::from("+");
    for &width in &widths {
        line.extend(std::iter::repeat_n('=', width + 2));
        line.push('+');
    }
    let separator = line.replace('=', "-");
    let mut out = String::new();
    addHeaderToStringBuilder(&mut out, &result.schema, &widths, &line);
    for row in &result.rows {
        if rowsAllPrimitive {
            addPrimitiveRowToStringBuilder(&mut out, row, &widths)?;
        } else {
            addComplexRowToStringBuilder(&mut out, row, &widths)?;
            out.push_str(&separator);
        }
        out.push('\n');
    }
    out.push_str(&line);
    out.push('\n');
    Ok(out)
}

pub fn logResultDataPretty(result: &TableResult, mut info: impl FnMut(&str)) -> Result<()> {
    let formatted = getResultDataPrettyString(result)?;
    for line in formatted.trim_end_matches('\n').split('\n') { info(line); }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Priority { Batch, Interactive }

pub struct QueryJobConfiguration<'a> {
    pub query: &'a str,
    pub useLegacySql: bool,
    pub priority: Option<Priority>,
    pub labels: Option<&'a Labels>,
    pub defaultDataset: Option<(&'a str, &'a str)>,
    pub dryRun: bool,
    pub useQueryCache: Option<bool>,
}

impl<'a> QueryJobConfiguration<'a> {
    fn new(query: &'a str, labels: Option<&'a Labels>) -> Self {
        Self {
            query, useLegacySql: false, priority: None, labels, defaultDataset: None,
            dryRun: false, useQueryCache: None,
        }
    }
}

pub enum Completion<J> {
    Interrupted,
    Missing,
    Failed { message: String, executionErrors: Vec<String> },
    Success(J),
}

/// BigQuery SDK operations. Keep the provider's original result and statistics
/// types, including paginated result handles, for consumers of executeQuery.
pub trait BigQuery {
    type Job;
    type Table;
    type Statistics;
    type ReadClient: BigQueryReadClient;

    fn getBigQueryEndPoint(executionProjectId: Option<&str>) -> Result<Self> where Self: Sized;
    fn randomUUID(&mut self) -> Result<String>;
    fn create(&mut self, id: &str, config: &QueryJobConfiguration<'_>) -> Result<Self::Job>;
    fn waitFor(&mut self, job: Self::Job) -> Result<Completion<Self::Job>>;
    fn getQueryResults(&mut self, job: &Self::Job) -> Result<()>;
    fn getJobResults(&mut self, job: &Self::Job) -> Result<Self::Table>;
    fn getStatistics(&mut self, job: &Self::Job) -> Result<Self::Statistics>;
    fn getDatasetLocation(&mut self, project: &str, dataset: &str) -> Result<String>;
    fn dryRunBytes(&mut self, location: &str, config: &QueryJobConfiguration<'_>) -> Result<i64>;
    fn getTableSize(&mut self, table: &TableReference) -> Result<(i64, i64)>;
    fn streamingBufferRows(&mut self, table: &TableReference) -> Result<Option<i64>>;
    fn firstCount(&mut self, result: &Self::Table) -> Result<Option<i64>>;
    fn createReadClient(&mut self) -> Result<Self::ReadClient>;
}

pub fn getBigQueryEndPoint<B: BigQuery>(executionProjectId: Option<&str>) -> Result<B> {
    B::getBigQueryEndPoint(executionProjectId)
}

fn submitQueryAndWaitForResults<B: BigQuery>(
    bigQuery: &mut B, config: &QueryJobConfiguration<'_>,
) -> Result<BigQueryResultAndStatistics<B::Table, B::Statistics>> {
    let id = bigQuery.randomUUID()?;
    let job = bigQuery.create(&id, config)?;
    let job = match bigQuery.waitFor(job)? {
        Completion::Interrupted => return Err(gatk("Interrupted while waiting for query job to complete")),
        Completion::Missing => return Err(gatk("Query job no longer exists")),
        Completion::Failed { message, executionErrors } => {
            for error in executionErrors {
                eprintln!("ERROR BigQueryUtils - Encountered BigQuery Execution Error: {error}");
            }
            return Err(gatk(message));
        }
        Completion::Success(job) => job,
    };
    // Both calls are observable: the service response may fail before the
    // job's paginated result is fetched.
    bigQuery.getQueryResults(&job)?;
    let result = bigQuery.getJobResults(&job)?;
    let stats = bigQuery.getStatistics(&job)?;
    Ok(BigQueryResultAndStatistics::new(result, stats))
}

pub fn executeQuery<B: BigQuery>(
    bigQuery: &mut B, query: &str, batch: bool, labels: Option<&Labels>,
) -> Result<BigQueryResultAndStatistics<B::Table, B::Statistics>> {
    let mut config = QueryJobConfiguration::new(query, labels);
    config.priority = Some(if batch { Priority::Batch } else { Priority::Interactive });
    submitQueryAndWaitForResults(bigQuery, &config)
}

pub fn executeQueryInDataset<B: BigQuery>(
    bigQuery: &mut B, project: &str, dataset: &str, query: &str, labels: Option<&Labels>,
) -> Result<BigQueryResultAndStatistics<B::Table, B::Statistics>> {
    let mut config = QueryJobConfiguration::new(query, labels);
    config.defaultDataset = Some((project, dataset));
    submitQueryAndWaitForResults(bigQuery, &config)
}

pub fn getEstimatedRowsInStreamingBuffer<B: BigQuery>(
    bigQuery: &mut B, table: &TableReference,
) -> Result<i64> {
    Ok(bigQuery.streamingBufferRows(table)?.unwrap_or(0))
}

fn getQueryCostBytesProcessedEstimate<B: BigQuery>(
    bigQuery: &mut B, query: &str, project: &str, dataset: &str,
) -> Result<i64> {
    let mut config = QueryJobConfiguration::new(query, None);
    config.dryRun = true;
    config.useQueryCache = Some(false);
    config.priority = Some(Priority::Interactive);
    let location = bigQuery.getDatasetLocation(project, dataset)?;
    bigQuery.dryRunBytes(&location, &config)
}

pub fn executeQueryWithStorageAPI<B: BigQuery>(
    query: &str, fields: &[String], project: &str, dataset: &str,
    functions: Option<&str>, batch: bool, labels: Option<&Labels>,
) -> Result<StorageAPIAvroReaderAndBigQueryStatistics<StorageAPIAvroReader<B::ReadClient>, B::Statistics>> {
    let mut client: B = getBigQueryEndPoint(Some(project))?;
    let temporary = format!("temp_table_{}", client.randomUUID()?.replace('-', "_"));
    let full = format!("{project}.{dataset}.{temporary}");
    let functions = functions.unwrap_or("");
    let estimate = getQueryCostBytesProcessedEstimate(
        &mut client, &format!("{functions}{query}"), project, dataset,
    )?;
    eprintln!("INFO  BigQueryUtils - Estimated {} MB scanned", estimate / 1_000_000);
    let statement = format!(
        "{functions} CREATE TABLE `{full}`\nOPTIONS(\n  expiration_timestamp=TIMESTAMP_ADD(CURRENT_TIMESTAMP(), INTERVAL 1 DAY)\n) AS\n{query}"
    );
    let response = executeQuery(&mut client, &statement, batch, labels)?;
    let table = TableReference::new(&full, fields)?;
    let (rows, bytes) = client.getTableSize(&table)?;
    eprintln!("INFO  BigQueryUtils - Query temp table created with {rows} rows and {bytes} bytes in size");
    let reader = StorageAPIAvroReader::new(client.createReadClient()?, &table)?;
    Ok(StorageAPIAvroReaderAndBigQueryStatistics::new(reader, response.queryStatistics))
}

pub enum ColumnValue<'a> {
    String(&'a str),
    Long(i64),
}

pub fn doRowsExistFor<B: BigQuery>(
    bigQuery: &mut B, table: &TableReference, column: &str, value: ColumnValue<'_>,
) -> Result<bool> {
    let name = table.getFQTableName();
    if name.contains(['`', '\\']) || column.is_empty() ||
        !column.bytes().all(|c| c.is_ascii_alphanumeric() || b"_.".contains(&c))
    {
        return Err(Failure(69, "Unsupported BigQuery table or column name".into()));
    }
    let literal = match value {
        ColumnValue::String(s) if s.contains(['\'', '\\', '\n', '\r']) =>
            return Err(Failure(69, "Unsupported BigQuery string literal".into())),
        ColumnValue::String(s) => format!("'{s}'"),
        ColumnValue::Long(n) => n.to_string(),
    };
    let predicate = format!("{column} = {literal}");
    let query = format!("SELECT COUNT(*) FROM `{name}` WHERE {predicate}");
    let result = executeQuery(bigQuery, &query, true, None)?;
    bigQuery.firstCount(&result.result)?
        .ok_or_else(|| gatk(format!("No rows returned from count of `{name}` for {predicate}")))
        .map(|n| n != 0)
}

/// Provider exceptions may wrap gRPC errors. Preserve the first causal
/// status and distinguish a missing code from an absent status object.
pub trait StatusRuntimeException: Error + 'static {
    type Code;
    fn status(&self) -> Option<Option<Self::Code>>;
}

pub fn extractCausalStatusRuntimeExceptionOrThrow<'a, E: StatusRuntimeException>(
    original: &'a (dyn Error + 'static),
) -> Result<&'a E> {
    let mut current = Some(original);
    while let Some(error) = current {
        if let Some(status) = error.downcast_ref::<E>() {
            return match status.status() {
                None => Err(gatk("StatusRuntimeException has null status")),
                Some(None) => Err(gatk("StatusRuntimeException status has null code")),
                Some(Some(_)) => Ok(status),
            };
        }
        current = error.source();
    }
    Err(gatk("No causal StatusRuntimeException found"))
}
