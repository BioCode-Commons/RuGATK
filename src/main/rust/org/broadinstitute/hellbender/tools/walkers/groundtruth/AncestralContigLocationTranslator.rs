//! Convert both endpoints into the maternal and paternal coordinate systems.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    location_translation_exception::{LocationTranslationException, TranslationError},
    queryname_sam::sam_error,
    read_constants::UNSET_POSITION,
    simple_interval::{Locatable, SimpleInterval},
    single_file_location_translator::SingleFileLocationTranslator,
};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::SAMRecord};
use std::collections::HashMap;

// GroundTruthReadsBuilder.C_MATERNAL and C_PATERNAL, in tuple order.
const ANCESTORS: [&str; 2] = ["maternal", "paternal"];

struct ContigTable {
    name: String,
    locations: SingleFileLocationTranslator,
}

pub struct AncestralContigLocationTranslator {
    basePath: HtsPath,
    translators: [HashMap<String, ContigTable>; 2],
}

impl AncestralContigLocationTranslator {
    pub fn new(basePath: HtsPath) -> Self {
        Self { basePath, translators: Default::default() }
    }

    fn translateBoth(
        &mut self, contig: &str, from: i32, endOf: impl Fn() -> HtsResult<i32>,
        describe: impl Fn(i32) -> HtsResult<String>,
    ) -> Result<(SimpleInterval, SimpleInterval), TranslationError> {
        let mut originalEnd = None;
        let mut translate = |which: usize| -> Result<SimpleInterval, TranslationError> {
            let ancestor = ANCESTORS[which];
            let cache = &mut self.translators[which];
            let table = match cache.get(contig) {
                Some(existing) => existing,
                None => {
                    // Append to the base URI exactly as in Java. Cache both
                    // the destination contig name and the opened table.
                    let path = HtsPath::new(&format!(
                        "{}{ancestor}.{contig}.csv", self.basePath.getURIString()
                    )).map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
                    let locations = SingleFileLocationTranslator::new(&path)?;
                    cache.entry(contig.to_owned()).or_insert(ContigTable {
                        name: format!("{contig}_{ancestor}"),
                        locations,
                    })
                }
            };
            let start = table.locations.translate(from)?;
            // Resolve the read end only after the first start lookup succeeds.
            let to = match originalEnd {
                Some(to) => to,
                None => *originalEnd.insert(endOf()?),
            };
            let end = table.locations.translate(to)?;
            if end <= start {
                return Err(TranslationError::Location(LocationTranslationException::new(
                    format!("location {} failed to translate for {ancestor}, start:{start} ,end:{end}",
                            describe(to)?)
                )));
            }
            SimpleInterval::new(Some(&table.name), start, end)
                .map_err(|e| Failure(3, e.to_string()).into())
        };
        Ok((translate(0)?, translate(1)?))
    }

    pub fn translate(
        &mut self, loc: &dyn Locatable,
    ) -> Result<(SimpleInterval, SimpleInterval), TranslationError> {
        self.translateBoth(
            loc.getContig().unwrap_or("null"), loc.getStart(), || Ok(loc.getEnd()),
            |_| Ok(loc.to_string()),
        )
    }

    /// GroundTruthReadsBuilder passes a SAMRecordToGATKReadAdapter. Keep its
    /// unset coordinates and commonToString output even on placed unmapped reads.
    pub fn translateRead(
        &mut self, read: &SAMRecord,
    ) -> Result<(SimpleInterval, SimpleInterval), TranslationError> {
        let unmapped = read.getReadUnmappedFlag() || read.getReferenceName() == "*"
            || read.getAlignmentStart() == SAMRecord::NO_ALIGNMENT_START;
        let contig = if unmapped { "null" } else { read.getReferenceName() };
        let start = if unmapped { UNSET_POSITION } else { read.getAlignmentStart() };
        self.translateBoth(contig, start, || {
            if unmapped { Ok(UNSET_POSITION) } else { read.getAlignmentEnd().map_err(sam_error) }
        }, |end| {
            let name = read.getReadName().unwrap_or("null");
            if unmapped || read.getCigar().map_err(sam_error)?.isEmpty() {
                Ok(format!("{name} UNMAPPED"))
            } else {
                Ok(format!("{name} {contig}:{start}-{end}"))
            }
        })
    }
}
