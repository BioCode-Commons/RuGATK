#![allow(non_snake_case)]
use crate::{
    abstract_sample_record_collection::AbstractSampleRecordCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_formats_utils::{floating, formatDouble},
    decile_collection::DecileCollection,
    failure::{Failure, HtsResult},
    parameter_enum::ParameterEnum,
    simple_sample_metadata::SimpleSampleMetadata,
};
use std::{io::Write, ops::Deref, path::Path};

#[derive(Clone, Debug, PartialEq)]
pub struct ParameterDecileCollection<T: ParameterEnum> {
    collection: AbstractSampleRecordCollection<(T, DecileCollection)>,
}

impl<T: ParameterEnum> ParameterDecileCollection<T> {
    pub const COLUMNS: [&'static str; 10] = [
        "PARAMETER_NAME",
        "POSTERIOR_10",
        "POSTERIOR_20",
        "POSTERIOR_30",
        "POSTERIOR_40",
        "POSTERIOR_50",
        "POSTERIOR_60",
        "POSTERIOR_70",
        "POSTERIOR_80",
        "POSTERIOR_90",
    ];

    pub fn new(
        metadata: SimpleSampleMetadata,
        entries: Vec<(T, DecileCollection)>,
    ) -> HtsResult<Self> {
        Self::fromCollection(AbstractSampleRecordCollection::new(metadata, entries))
    }

    fn fromCollection(
        collection: AbstractSampleRecordCollection<(T, DecileCollection)>,
    ) -> HtsResult<Self> {
        // Parameter sets are small enums. Keep their original table order and
        // reject duplicates instead of silently replacing a previous entry.
        for (i, (key, _)) in collection.getRecords().iter().enumerate() {
            if collection.getRecords()[..i]
                .iter()
                .any(|(previous, _)| previous == key)
            {
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalStateException: Duplicate key {}",
                        key.toString()
                    ),
                ));
            }
        }
        Ok(Self { collection })
    }

    fn parseDecilesFromDataLine(row: &[&str], indices: &[usize]) -> HtsResult<DecileCollection> {
        let mut values = [0.0; 9];
        for (value, &index) in values.iter_mut().zip(indices) {
            *value = floating(row[index])?;
        }
        // Upstream constructs a fresh DecileCollection from the nine parsed
        // values. The LEGACY rank of decile k for n=9 is exactly k.
        DecileCollection::new(&values)
    }

    fn appendDecilesToDataLine(
        output: &mut impl Write,
        deciles: &DecileCollection,
    ) -> std::io::Result<()> {
        for &d in deciles.getAll() {
            write!(output, "\t{}", formatDouble(d))?;
        }
        Ok(())
    }

    pub fn fromFile(file: &Path) -> HtsResult<Self> {
        let collection =
            AbstractSampleRecordCollection::read(file, &Self::COLUMNS, |row, indices| {
                let name = row[indices[0]];
                let key = T::valueOf(name).ok_or_else(|| {
                    illegalArgument(format!("No enum constant {}.{name}", T::CLASS_NAME))
                })?;
                Ok((key, Self::parseDecilesFromDataLine(row, &indices[1..])?))
            })?;
        Self::fromCollection(collection)
    }

    pub fn getDeciles(&self, parameter: T) -> Option<&DecileCollection> {
        self.getRecords()
            .iter()
            .find_map(|(key, value)| (*key == parameter).then_some(value))
    }

    pub fn write(&self, outputFile: &Path) -> HtsResult<()> {
        self.writeRecords(outputFile, &Self::COLUMNS, |(key, value), writer| {
            writer.write_all(key.toString().as_bytes())?;
            Self::appendDecilesToDataLine(writer, value)?;
            writeln!(writer)
        })
    }
}

impl<T: ParameterEnum> Deref for ParameterDecileCollection<T> {
    type Target = AbstractSampleRecordCollection<(T, DecileCollection)>;
    fn deref(&self) -> &Self::Target {
        &self.collection
    }
}
