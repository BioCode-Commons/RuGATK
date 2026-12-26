#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio::CopyRatio,
    copy_ratio_collection::CopyRatioCollection,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    variant_walker::native::user,
};
use std::{path::Path, sync::Arc};

pub struct SVDDenoisedCopyRatioResult {
    standardizedCopyRatios: Arc<CopyRatioCollection>,
    denoisedCopyRatios: Arc<CopyRatioCollection>,
}

impl SVDDenoisedCopyRatioResult {
    pub fn new(
        metadata: SimpleSampleLocatableMetadata,
        intervals: &[&SimpleInterval],
        standardizedCopyRatioValues: &[f64],
        denoisedCopyRatioValues: &[f64],
    ) -> HtsResult<Self> {
        if intervals.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        for (values, kind) in [
            (standardizedCopyRatioValues, "standardized"),
            (denoisedCopyRatioValues, "denoised"),
        ] {
            if intervals.len() != values.len() {
                return Err(illegalArgument(format!(
                    "Number of intervals and columns in {kind} copy-ratio values must match."
                )));
            }
        }
        let build = |metadata, values: &[f64]| {
            let records = intervals
                .iter()
                .zip(values)
                .map(|(&v, &value)| CopyRatio::new(v.clone(), value))
                .collect::<HtsResult<Vec<_>>>()?;
            CopyRatioCollection::new(metadata, records).map(Arc::new)
        };
        // The no-panel path supplies the same row twice. Its immutable output
        // collection can be shared without changing the order of file writes.
        let (standardizedCopyRatios, denoisedCopyRatios) =
            if std::ptr::eq(standardizedCopyRatioValues, denoisedCopyRatioValues) {
                let values = build(metadata, standardizedCopyRatioValues)?;
                (Arc::clone(&values), values)
            } else {
                (
                    build(metadata.clone(), standardizedCopyRatioValues)?,
                    build(metadata, denoisedCopyRatioValues)?,
                )
            };
        Ok(Self {
            standardizedCopyRatios,
            denoisedCopyRatios,
        })
    }

    pub fn getStandardizedCopyRatios(&self) -> &CopyRatioCollection {
        &self.standardizedCopyRatios
    }
    pub fn getDenoisedCopyRatios(&self) -> &CopyRatioCollection {
        &self.denoisedCopyRatios
    }

    pub fn write(&self, standardized: &Path, denoised: &Path) -> HtsResult<()> {
        let write = |values: &CopyRatioCollection, path: &Path| {
            values.write(path).map_err(|err| {
                if err.0 != 2 {
                    return err;
                }
                let detail = err.1.split(" (os error ").next().unwrap_or(&err.1);
                let Ok(absolute) = std::path::absolute(path) else {
                    return Failure(2, err.1);
                };
                user(format!(
                    "Couldn't write file {} because exception {} ({detail})",
                    absolute.display(),
                    path.display()
                ))
            })
        };
        write(self.getStandardizedCopyRatios(), standardized)?;
        write(self.getDenoisedCopyRatios(), denoised)
    }
}
