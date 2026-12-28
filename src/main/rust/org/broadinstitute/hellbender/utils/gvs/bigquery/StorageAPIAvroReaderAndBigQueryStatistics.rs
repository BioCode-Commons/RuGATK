use super::GATKAvroReader;

pub struct StorageAPIAvroReaderAndBigQueryStatistics<R: GATKAvroReader, S> {
    pub storageAPIAvroReader: R,
    pub queryStatistics: S,
}

impl<R: GATKAvroReader, S> StorageAPIAvroReaderAndBigQueryStatistics<R, S> {
    pub fn new(storageAPIAvroReader: R, queryStatistics: S) -> Self {
        Self { storageAPIAvroReader, queryStatistics }
    }
}
