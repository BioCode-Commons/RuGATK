/// Preserve both objects returned by the query job, including provider-specific metadata.
pub struct BigQueryResultAndStatistics<T, S> {
    pub result: T,
    pub queryStatistics: S,
}

impl<T, S> BigQueryResultAndStatistics<T, S> {
    pub fn new(result: T, queryStatistics: S) -> Self {
        Self { result, queryStatistics }
    }
}
