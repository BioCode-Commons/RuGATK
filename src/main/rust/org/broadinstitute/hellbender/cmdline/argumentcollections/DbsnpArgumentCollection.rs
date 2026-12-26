//! Shared optional dbSNP FeatureInput used by the germline walkers.
#![allow(non_snake_case)]

use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec;

pub(crate) const DBSNP_LONG_NAME: &str = "dbsnp";
pub(crate) const DBSNP_SHORT_NAME: &str = "D";
pub(crate) const ARGUMENT: ArgumentSpec<'static> =
    ArgumentSpec::new(DBSNP_LONG_NAME, DBSNP_SHORT_NAME, false, false).taggable();

#[cfg(feature = "gkl-bgzf")]
use crate::{
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::sequences,
    variant_walker::native::user,
};

#[cfg(feature = "gkl-bgzf")]
pub(crate) struct DbsnpArgumentCollection {
    pub(crate) dbsnp: Option<FeatureDataSource>,
}

#[cfg(feature = "gkl-bgzf")]
impl DbsnpArgumentCollection {
    pub(crate) fn new(
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        let tag = args.tags(DBSNP_LONG_NAME).first().and_then(Option::as_deref);
        let dbsnp = args
            .get(DBSNP_LONG_NAME)
            .filter(|value| tag.is_some() || *value != "null")
            .map(|path| FeatureDataSource::new(path, tag))
            .transpose()?;
        Ok(Self { dbsnp })
    }

    pub(crate) fn getSequenceDictionary(&self) -> HtsResult<Option<Vec<(String, i32)>>> {
        let Some(source) = &self.dbsnp else {
            return Ok(None);
        };
        source.reader.getFileHeader().getSequenceDictionary()
            .map_err(user)?.as_ref().map(sequences).transpose()
    }
}
