//! BED traversal retains the full feature span for partly overlapping intervals.
use crate::{
    failure::HtsResult,
    feature_interval_iterator_native::{queryFailure, queryFeatures},
    feature_manager_native::{checkFeatureInput, getCodecForFile, Codec},
    gatk_path::GATKPath,
    index_utils_native::createSequenceDictionaryFromFeatureIndex,
    required_interval_argument_collection::checkIndex,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{util::Locatable, SAMSequenceDictionary},
    tribble::{bed::FullBEDFeature, AbstractFeatureReader, FeatureReader},
};
use std::{io, path::Path};

pub(crate) struct ExampleFeatureWalker {
    reader: Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>,
    raw: String,
    indexed: bool,
    pub(crate) dictionary: Option<SAMSequenceDictionary>,
}
impl ExampleFeatureWalker {
    pub(crate) fn open(file: &GATKPath<'_>, temp: Option<&Path>) -> HtsResult<Self> {
        let raw = file.getRawInputString();
        let uri = file.getURIString();
        let path = file.toPath()?;
        if !path.exists() {
            return Err(user(uri));
        }
        checkFeatureInput(temp, path, uri)?;
        let Codec::Bed(codec) = getCodecForFile(uri)? else {
            return Err(user(format!(
                "File {raw} contains features of the wrong type."
            )));
        };
        let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(uri, codec, false)
            .map_err(queryFailure)?;
        let indexed = reader.hasIndex().map_err(queryFailure)?;
        checkIndex(raw, file.getTag(), indexed)?;
        let dictionary = if indexed {
            createSequenceDictionaryFromFeatureIndex(path, uri)?
        } else {
            None
        };
        Ok(Self {
            reader,
            raw: raw.to_owned(),
            indexed,
            dictionary,
        })
    }
    pub(crate) fn check_ranges(&self, bounded: bool) -> HtsResult<()> {
        if bounded && !self.indexed {
            return Err(user(format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",self.raw)));
        }
        Ok(())
    }
    pub(crate) fn traverse(
        &mut self,
        ranges: &[SimpleInterval],
        bounded: bool,
        mut apply: impl FnMut(&SimpleInterval) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut visit = |row: io::Result<FullBEDFeature>| {
            let row = row.map_err(queryFailure)?;
            let loc = SimpleInterval::new(row.getContig(), row.getStart(), row.getEnd())
                .map_err(|e| crate::queryname_sam::exception(e.class, e.message))?;
            apply(&loc)
        };
        let result = if bounded {
            queryFeatures(self.reader.as_mut(), ranges, |reader, q| {
                reader.query(q.getContig(), q.getStart(), q.getEnd())
            })
            .try_for_each(visit)
        } else {
            let mut iter = self.reader.iterator().map_err(queryFailure)?;
            let result = iter.by_ref().try_for_each(&mut visit);
            iter.close();
            result
        };
        result.and(self.reader.close().map_err(queryFailure))
    }
}
