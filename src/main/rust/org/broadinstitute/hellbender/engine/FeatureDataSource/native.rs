//! FeatureDataSource.getGenomicsDBFeatureReader for local gendb inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genomicsdb_export::GenomicsDBFeatureReader,
    genomicsdb_options::GenomicsDBOptions,
};
use std::{io, path::Path};

pub(crate) fn getGenomicsDBFeatureReader(
    workspace: &Path,
    options: GenomicsDBOptions<'_>,
) -> HtsResult<GenomicsDBFeatureReader> {
    if matches!(workspace.try_exists(), Ok(false)) {
        return Err(Failure(
            2,
            format!(
                "GenomicsDB workspace drivingVariantFile:gendb://{} does not exist",
                workspace.display()
            ),
        ));
    }
    GenomicsDBFeatureReader::new(workspace, options).map_err(|e| {
        if e.kind() == io::ErrorKind::Unsupported {
            Failure(69, e.to_string())
        } else {
            Failure(2, "Couldn't create GenomicsDBFeatureReader".to_owned())
        }
    })
}
