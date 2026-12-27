//! The engine owns the data sources. A walker can only query the contexts
//! passed to its apply method.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use std::convert::Infallible;

pub struct WalkerBase;

fn directAccess(source: &str) -> HtsResult<Infallible> {
    Err(Failure(
        3,
        format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Should never directly access the engine {source} in walker tool classes outside of the engine package. Walker tools should get their data via apply() instead."
        ),
    ))
}

impl WalkerBase {
    pub fn directlyAccessEngineReferenceDataSource(&self) -> HtsResult<Infallible> {
        directAccess("ReferenceDataSource")
    }

    pub fn directlyAccessEngineReadsDataSource(&self) -> HtsResult<Infallible> {
        directAccess("ReadsDataSource")
    }

    pub fn directlyAccessEngineFeatureManager(&self) -> HtsResult<Infallible> {
        directAccess("FeatureManager")
    }
}
