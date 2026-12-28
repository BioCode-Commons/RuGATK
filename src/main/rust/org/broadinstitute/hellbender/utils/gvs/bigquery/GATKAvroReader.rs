use super::Result;

/// Iterable and CloseableIterator share a single cursor. A session without
/// any streams has no parsed Avro schema.
pub trait GATKAvroReader {
    type Schema;
    type GenericRecord;

    fn getSchema(&self) -> Option<&Self::Schema>;
    fn iterator(&mut self) -> &mut Self { self }
    fn hasNext(&self) -> bool;
    fn next(&mut self) -> Result<Self::GenericRecord>;
    fn close(&mut self) -> Result<()>;
}
