#![allow(non_snake_case)]
use crate::{
    abstract_sample_record_collection::AbstractSampleRecordCollection,
    copy_number_formats_utils::{
        dataLineDouble, floating, integer, readColumnsFromHeader, readNumberedRecords,
    },
    copy_number_posterior_distribution::CopyNumberPosteriorDistribution as Posterior,
    failure::{Failure, HtsResult},
    germline_cnv_naming_constants::COPY_NUMBER_TABLE_COLUMN_PREFIX,
    integer_copy_number_state::IntegerCopyNumberState as State,
    variant_walker::native::user,
};
use std::{io::Write, ops::Deref, path::Path, sync::Arc};

#[derive(Clone, Debug, PartialEq)]
pub struct CopyNumberPosteriorDistributionCollection {
    collection: AbstractSampleRecordCollection<Posterior>,
    columnCollection: Vec<String>,
    copyNumberStates: Vec<State>,
}
impl Deref for CopyNumberPosteriorDistributionCollection {
    type Target = AbstractSampleRecordCollection<Posterior>;
    fn deref(&self) -> &Self::Target {
        &self.collection
    }
}
impl CopyNumberPosteriorDistributionCollection {
    pub(crate) fn intoRecords(self) -> Vec<Posterior> {
        self.collection.intoRecords()
    }

    fn parseIntegerCopyNumber(label: &str) -> HtsResult<State> {
        let index=label.strip_prefix(COPY_NUMBER_TABLE_COLUMN_PREFIX).ok_or_else(||user(format!("Bad input: The column names of the copy number posterior file must start with {COPY_NUMBER_TABLE_COLUMN_PREFIX}.")))?;
        State::new(integer(index).map_err(|_|user(format!("Bad input: Could not parse copy-number column string ({label}) to an integer copy-number.")))?)
    }
    pub fn fromFile(inputFile: &Path) -> HtsResult<Self> {
        let columnCollection = readColumnsFromHeader(inputFile)?;
        let copyNumberStates = columnCollection
            .iter()
            .map(|s| Self::parseIntegerCopyNumber(s))
            .collect::<HtsResult<Vec<_>>>()?;
        let mut sorted = copyNumberStates.clone();
        sorted.sort_unstable();
        let dup = sorted.windows(2).find(|s| s[0] == s[1]).map(|s| s[0]);
        let states: Arc<[State]> = sorted.into();
        let columns = columnCollection
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        let (_, sample, records) = readNumberedRecords(inputFile, true, &columns, |row, _, n| {
            // DataLine.getDouble(int) indexes by copy number, not by header order.
            let mut values = Vec::with_capacity(states.len());
            for state in states.iter() {
                let i = state.getCopyNumber() as usize;
                let token=row.get(i).ok_or_else(||user(format!("Bad input: Validation error occurred on line {n} of the posterior file: invalid column index {i}")))?;
                values.push(floating(token)?);
            }
            if let Some(s) = dup {
                return Err(Failure(
                    3,
                    format!("java.lang.IllegalStateException: Duplicate key {s}"),
                ));
            }
            Posterior::fromSorted(states.clone(),values.into_boxed_slice()).map_err(|e|{
            let reason=e.1.strip_prefix("java.lang.IllegalArgumentException: ").unwrap_or(&e.1);
            user(format!("Bad input: Validation error occurred on line {n} of the posterior file: {reason}"))
        })
        })?;
        let collection =
            AbstractSampleRecordCollection::new(sample.expect("validated sample"), records);
        Ok(Self {
            collection,
            columnCollection,
            copyNumberStates,
        })
    }
    pub fn write(&self, path: &Path) -> HtsResult<()> {
        let columns = self
            .columnCollection
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        self.collection.writeRecords(path, &columns, |r, w| {
            for (i, &s) in self.copyNumberStates.iter().enumerate() {
                if i != 0 {
                    w.write_all(b"\t")?;
                }
                let value = r
                    .getCopyNumberPosterior(s)
                    .map_err(|e| std::io::Error::other(e.1))?;
                w.write_all(dataLineDouble(value).as_bytes())?;
            }
            writeln!(w)
        })
    }
}
