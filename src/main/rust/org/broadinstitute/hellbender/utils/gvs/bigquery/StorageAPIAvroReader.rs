use super::{gatk, Failure, GATKAvroReader, Result, TableReference};
use std::sync::Arc;

/// Input to the provider's CreateReadSession call. An absent row restriction
/// leaves the field unset, while an explicitly empty restriction is retained.
pub struct CreateReadSessionRequest {
    pub parent: String,
    pub table: String,
    pub selectedFields: Arc<[String]>,
    pub rowRestriction: Option<String>,
    pub dataFormat: &'static str,
    pub maxStreamCount: i32,
}

pub struct ReadSession {
    pub name: String,
    pub streams: Vec<String>,
    pub avroSchema: String,
    pub estimatedTotalBytesScanned: i64,
}

/// Operations implemented by the BigQuery Storage transport and Avro codec.
/// Decoding advances the slice by exactly one datum in a ReadRows response.
pub trait BigQueryReadClient {
    type Schema;
    type Record;

    fn createReadSession(&mut self, request: CreateReadSessionRequest) -> Result<ReadSession>;
    fn parseSchema(&mut self, json: &str) -> Result<Self::Schema>;
    fn readRows(&mut self, streamName: &str) -> Result<()>;
    fn nextAvroRows(&mut self) -> Result<Option<Vec<u8>>>;
    fn readDatum(&mut self, schema: &Self::Schema, input: &mut &[u8]) -> Result<Self::Record>;
    fn shutdownNow(&mut self);
    fn close(&mut self) -> Result<()>;
}

pub struct StorageAPIAvroReader<C: BigQueryReadClient> {
    client: C,
    schema: Option<C::Schema>,
    currentAvroRows: Vec<u8>,
    decoder: usize,
    nextRow: Option<C::Record>,
    session: ReadSession,
    closed: bool,
}

impl<C: BigQueryReadClient> StorageAPIAvroReader<C> {
    pub fn new(client: C, tableRef: &TableReference) -> Result<Self> {
        Self::withOptions(client, tableRef, None, None)
    }

    pub fn withParentProject(client: C, tableRef: &TableReference, parent: &str) -> Result<Self> {
        Self::withOptions(client, tableRef, None, Some(parent))
    }

    pub fn withOptions(
        mut client: C,
        tableRef: &TableReference,
        rowRestriction: Option<&str>,
        parentProjectId: Option<&str>,
    ) -> Result<Self> {
        let parent = parentProjectId.filter(|s| !s.is_empty()).unwrap_or(&tableRef.tableProject);
        let request = CreateReadSessionRequest {
            parent: format!("projects/{parent}"),
            table: format!("projects/{}/datasets/{}/tables/{}",
                tableRef.tableProject, tableRef.tableDataset, tableRef.tableName),
            selectedFields: Arc::clone(&tableRef.fields),
            rowRestriction: rowRestriction.map(str::to_owned),
            dataFormat: "AVRO",
            maxStreamCount: 1,
        };
        let session = match client.createReadSession(request) {
            Ok(session) => session,
            Err(error) => {
                client.shutdownNow();
                let _ = client.close();
                return Err(error);
            }
        };
        let mut reader = Self {
            client, session, schema: None, nextRow: None,
            currentAvroRows: Vec::new(), decoder: 0, closed: false,
        };
        if let Some(name) = reader.session.streams.first() {
            reader.schema = Some(reader.client.parseSchema(&reader.session.avroSchema)?);
            reader.client.readRows(name)?;
            reader.loadNextRow()?;
        }
        Ok(reader)
    }

    pub fn getEstimatedTotalBytesScanned(&self) -> i64 {
        self.session.estimatedTotalBytesScanned
    }

    fn loadNextRow(&mut self) -> Result<()> {
        if self.decoder == self.currentAvroRows.len() {
            // The original advances by at most one response. An empty batch
            // ends this traversal, even if the provider has more responses.
            self.fetchNextAvroRows()?;
        }
        let mut input = &self.currentAvroRows[self.decoder..];
        if input.is_empty() {
            self.nextRow = None;
            return Ok(());
        }
        let schema = self.schema.as_ref().ok_or_else(|| gatk("I/O error"))?;
        let before = input.len();
        let record = self.client.readDatum(schema, &mut input)?;
        if input.len() >= before {
            return Err(gatk("I/O error"));
        }
        self.decoder += before - input.len();
        self.nextRow = Some(record);
        Ok(())
    }

    fn fetchNextAvroRows(&mut self) -> Result<()> {
        self.currentAvroRows = self.client.nextAvroRows()?.unwrap_or_default();
        self.decoder = 0;
        Ok(())
    }
}

impl<C: BigQueryReadClient> GATKAvroReader for StorageAPIAvroReader<C> {
    type Schema = C::Schema;
    type GenericRecord = C::Record;

    fn getSchema(&self) -> Option<&Self::Schema> { self.schema.as_ref() }
    fn hasNext(&self) -> bool { self.nextRow.is_some() }

    fn next(&mut self) -> Result<Self::GenericRecord> {
        let record = self.nextRow.take().ok_or_else(|| Failure(3,
            "java.util.NoSuchElementException: next() called when ! hasNext()".to_owned()))?;
        // Prefetch errors belong to this call. Do not yield the pending
        // record before the next datum has been loaded successfully.
        if let Err(e) = self.loadNextRow() {
            self.nextRow = Some(record);
            return Err(e);
        }
        Ok(record)
    }

    fn close(&mut self) -> Result<()> {
        if self.closed { return Ok(()); }
        self.closed = true;
        self.client.shutdownNow();
        self.client.close()
    }
}

impl<C: BigQueryReadClient> Drop for StorageAPIAvroReader<C> {
    fn drop(&mut self) {
        let _ = self.close();
    }
}
