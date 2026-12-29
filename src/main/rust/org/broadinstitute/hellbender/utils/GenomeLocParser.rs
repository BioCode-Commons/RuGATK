//! Resolve textual coordinates and validate closed intervals against a
//! borrowed dictionary. Locations retain the dictionary index, not a copy
//! of the name, as in the other native traversal APIs.
#![allow(non_snake_case)]

pub use crate::genome_loc::GenomeLoc;
use crate::{
    command_line_program_native::{debugEnabled, warnEnabled},
    failure::Failure,
    interval_utils::getResolvedIntervals,
    mru_caching_sam_sequence_dictionary::MRUCachingSAMSequenceDictionary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        reference::ReferenceSequenceFile, util::Locatable, SAMRecord,
        SAMSequenceDictionary, SAMSequenceRecord,
    },
    tribble::Feature,
};

type Result<T> = std::result::Result<T, Failure>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValidationLevel {
    STANDARD,
    NONE,
}

pub struct GenomeLocParser<'d> {
    contigInfo: MRUCachingSAMSequenceDictionary<'d>,
    validationLevel: ValidationLevel,
}

#[cold]
fn malformed(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Badly formed genome unclippedLoc: {message}"))
}

#[cold]
fn vglHelper(message: impl std::fmt::Display) -> Failure {
    malformed(format!("Parameters to GenomeLocParser are incorrect:{message}"))
}

#[cold]
fn missing_record(method: &str) -> Failure {
    Failure(3, format!(
        "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.{method}()\" because the sequence record is null"
    ))
}

impl<'d> GenomeLocParser<'d> {
    pub const UNMAPPED_LOC_NAME: &'static str = "unmapped";

    pub fn new(dict: impl Into<Option<&'d SAMSequenceDictionary>>) -> Result<Self> {
        Self::with_validation(dict.into(), Some(ValidationLevel::STANDARD))
    }

    pub fn from_reference(file: &'d dyn ReferenceSequenceFile) -> Result<Self> {
        Self::new(file.getSequenceDictionary())
    }

    pub fn with_validation(
        dict: Option<&'d SAMSequenceDictionary>, level: Option<ValidationLevel>,
    ) -> Result<Self> {
        let validationLevel = level.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: validation level cannot be null".into(),
        ))?;
        let dict = dict.ok_or_else(|| Failure(1, "Failed to load reference dictionary".into()))?;
        let contigInfo = MRUCachingSAMSequenceDictionary::new(dict)?;
        if debugEnabled() {
            eprintln!("DEBUG GenomeLocParser - Prepared reference sequence contig dictionary");
            for r in dict.getSequences() {
                eprintln!("DEBUG GenomeLocParser -  {} ({} bp)",
                    r.getSequenceName().unwrap_or("null"), r.getSequenceLength());
            }
        }
        Ok(Self { contigInfo, validationLevel })
    }

    pub fn getSequenceDictionary(&self) -> &'d SAMSequenceDictionary {
        self.contigInfo.getDictionary()
    }

    pub fn contigIsInDictionary(&self, contig: Option<&str>) -> bool {
        contig.is_some_and(|name| self.contigInfo.hasContig(name).expect("non-null name"))
    }

    pub fn getContigInfo(&mut self, contig: Option<&str>) -> Result<Option<&'d SAMSequenceRecord>> {
        if !self.contigIsInDictionary(contig) {
            let name = contig.unwrap_or("null");
            return Err(malformed(format!(
                "Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary"
            )));
        }
        self.contigInfo.getSequence(contig)
    }

    pub fn getContigIndex(&mut self, contig: Option<&str>) -> Result<i32> {
        self.getContigInfo(contig)?.map(SAMSequenceRecord::getSequenceIndex)
            .ok_or_else(|| missing_record("getSequenceIndex"))
    }

    pub fn getContigIndexWithoutException(&mut self, contig: Option<&str>) -> Result<i32> {
        if !self.contigIsInDictionary(contig) {
            return Ok(-1);
        }
        self.contigInfo.getSequenceIndex(contig)
    }

    pub fn createGenomeLoc(&mut self, contig: &str, start: i32, stop: i32) -> Result<GenomeLoc> {
        self.createGenomeLocChecked(Some(contig), start, stop, false)
    }

    pub fn createGenomeLocAtPosition(&mut self, contig: &str, pos: i32) -> Result<GenomeLoc> {
        self.createGenomeLoc(contig, pos, pos)
    }

    pub fn createGenomeLocChecked(
        &mut self, contig: Option<&str>, start: i32, stop: i32, mustBeOnReference: bool,
    ) -> Result<GenomeLoc> {
        let index = self.getContigIndex(contig)?;
        self.createGenomeLocWithIndex(contig, index, start, stop, mustBeOnReference)
    }

    pub fn createGenomeLocWithIndex(
        &mut self, contig: Option<&str>, index: i32, start: i32, stop: i32, mustBeOnReference: bool,
    ) -> Result<GenomeLoc> {
        let record = self.validateRecord(contig, index, start, stop, mustBeOnReference)?;
        let length = record.or_else(|| self.getSequenceDictionary().getSequenceByIndex(index))
            .map_or(0, SAMSequenceRecord::getSequenceLength);
        Ok(GenomeLoc { index, start, stop, length })
    }

    fn validateRecord(
        &mut self, contig: Option<&str>, index: i32, start: i32, stop: i32, mustBeOnReference: bool,
    ) -> Result<Option<&'d SAMSequenceRecord>> {
        if self.validationLevel == ValidationLevel::NONE {
            return Ok(None);
        }
        let name = contig.unwrap_or("null");
        if stop < start {
            return Err(vglHelper(format!(
                "The stop position {stop} is less than start {start} in contig {name}"
            )));
        }
        let record = self.contigInfo.getSequence(contig)?
            .ok_or_else(|| missing_record("getSequenceIndex"))?;
        let actual = record.getSequenceIndex();
        if index != actual {
            return Err(vglHelper(format!(
                "The contig index {index} is bad, doesn't equal the contig index {actual} of the contig from a string {name}"
            )));
        }
        if mustBeOnReference {
            if start < 1 {
                return Err(vglHelper(format!("The start position {start} is less than 1")));
            }
            if stop < 1 {
                return Err(vglHelper(format!("The stop position {stop} is less than 1")));
            }
            let size = record.getSequenceLength();
            if size == SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH {
                if warnEnabled() {
                    eprintln!("WARN  GenomeLocParser - The available sequence dictionary does not contain a sequence length for contig ({name}). Skipping validation of the genome loc end coordinate ({stop}).");
                }
            } else if start > size || stop > size {
                return Err(vglHelper(format!(
                    "The genome loc coordinates {start}-{stop} exceed the contig size ({size})"
                )));
            }
        }
        Ok(Some(record))
    }

    pub fn validateGenomeLoc<'a>(
        &mut self, contig: Option<&'a str>, index: i32, start: i32, stop: i32, mustBeOnReference: bool,
    ) -> Result<Option<&'a str>>
    where
        'd: 'a,
    {
        Ok(match self.validateRecord(contig, index, start, stop, mustBeOnReference)? {
            Some(record) => record.getSequenceName(),
            None => contig,
        })
    }

    pub fn isValidGenomeLoc(&mut self, contig: Option<&str>, start: i32, stop: i32) -> Result<bool> {
        self.isValidGenomeLocChecked(contig, start, stop, true)
    }

    pub fn isValidGenomeLocChecked(
        &mut self, contig: Option<&str>, start: i32, stop: i32, mustBeOnReference: bool,
    ) -> Result<bool> {
        let index = self.getContigIndexWithoutException(contig)?;
        match self.validateRecord(contig, index, start, stop, mustBeOnReference) {
            Ok(_) => Ok(true),
            Err(e) if e.0 == 2 || e.1.starts_with("org.broadinstitute.hellbender.exceptions.GATKException:") => Ok(false),
            Err(e) => Err(e),
        }
    }

    pub fn isUnmappedGenomeLocString(raw: Option<&str>) -> bool {
        raw.is_some_and(|s| s.trim_matches(|c| c <= ' ').eq_ignore_ascii_case(Self::UNMAPPED_LOC_NAME))
    }

    pub fn getUnambiguousInterval<'a>(
        query: &str, allResolvedIntervals: &'a [SimpleInterval],
    ) -> Result<&'a SimpleInterval> {
        match allResolvedIntervals {
            [interval] => Ok(interval),
            [] => Err(malformed(format!("Query interval \"{query}\" is not valid for this input."))),
            many => {
                let names = many.iter().map(SimpleInterval::getContig).collect::<Vec<_>>().join(" or ");
                Err(malformed(format!(
                    "The query interval \"{query}\" is ambiguous and can be interpreted as a query against more than one contig: \"{names}\". The ambiguity can be resolved by providing the interval in a BED file (using zero-based, half-open coordinates)."
                )))
            }
        }
    }

    pub fn parseGenomeLoc(&mut self, rawStr: &str) -> Result<GenomeLoc> {
        let query = rawStr.trim_matches(|c| c <= ' ');
        if Self::isUnmappedGenomeLocString(Some(query)) {
            return Ok(GenomeLoc::UNMAPPED);
        }
        let resolved = getResolvedIntervals(query, self.getSequenceDictionary()).map_err(|e| {
            malformed(format!("Failed to parse Genome Location string: {query}: {}", e.message))
        })?;
        let interval = Self::getUnambiguousInterval(query, &resolved)?;
        let name = interval.getContig();
        if !self.contigIsInDictionary(Some(name)) {
            return Err(malformed(format!(
                "Contig '{name}' does not match any contig in the GATK sequence dictionary derived from the reference; are you sure you are using the correct reference fasta file?"
            )));
        }
        let stop = if interval.getEnd() == i32::MAX {
            self.getContigInfo(Some(name))?.ok_or_else(|| missing_record("getSequenceLength"))?
                .getSequenceLength()
        } else {
            interval.getEnd()
        };
        self.createGenomeLocChecked(Some(name), interval.getStart(), stop, true)
    }

    /// Native readers expose the SAM record directly. Mirror the adapter's
    /// unset-coordinate checks before requesting its end position.
    pub fn createGenomeLocFromRead(&mut self, read: &SAMRecord) -> Result<GenomeLoc> {
        if read.getReadUnmappedFlag()
            || read.getReferenceName() == SAMRecord::NO_ALIGNMENT_REFERENCE_NAME
            || read.getAlignmentStart() == SAMRecord::NO_ALIGNMENT_START
        {
            return Ok(GenomeLoc::UNMAPPED);
        }
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(crate::queryname_sam::sam_error)?.max(start);
        let name = read.getReferenceName();
        let index = self.getSequenceDictionary().getSequenceIndex(name);
        self.createGenomeLocWithIndex(Some(name), index, start, end, false)
    }

    pub fn createGenomeLocFromFeature(&mut self, feature: &dyn Feature) -> Result<GenomeLoc> {
        self.createGenomeLocFromFeatureChecked(feature, true)
    }

    pub fn createGenomeLocFromFeatureChecked(
        &mut self, feature: &dyn Feature, mustBeOnReference: bool,
    ) -> Result<GenomeLoc> {
        self.createGenomeLocChecked(
            feature.getContig(), feature.getStart(), feature.getEnd(), mustBeOnReference,
        )
    }

    pub fn createGenomeLocFromLocatable(&mut self, input: Option<&dyn Locatable>) -> Result<GenomeLoc> {
        let loc = input.ok_or_else(|| Failure(
            3, "java.lang.IllegalArgumentException: the input locatable cannot be null".into(),
        ))?;
        self.createGenomeLocChecked(loc.getContig(), loc.getStart(), loc.getEnd(), false)
    }

    pub fn createOverEntireContig(&mut self, name: &str) -> Result<GenomeLoc> {
        let record = self.contigInfo.getSequence(name)?
            .ok_or_else(|| missing_record("getSequenceIndex"))?;
        self.createGenomeLocWithIndex(
            Some(name), record.getSequenceIndex(), 1, record.getSequenceLength(), true,
        )
    }

    fn byIndex(&mut self, index: i32) -> Result<&'d SAMSequenceRecord> {
        self.contigInfo.getSequence(index)?.ok_or_else(|| missing_record("getSequenceLength"))
    }

    pub fn createGenomeLocAtStart(&mut self, loc: GenomeLoc, maxBasePairs: i32) -> Result<Option<GenomeLoc>> {
        if loc == GenomeLoc::UNMAPPED {
            return Ok(None);
        }
        let record = self.byIndex(loc.index)?;
        let start = loc.start.wrapping_sub(maxBasePairs).max(1);
        let stop = loc.start.wrapping_sub(1);
        if stop < 1 {
            return Ok(None);
        }
        self.createGenomeLocWithIndex(record.getSequenceName(), record.getSequenceIndex(), start, stop, true)
            .map(Some)
    }

    pub fn createGenomeLocAtStop(&mut self, loc: GenomeLoc, maxBasePairs: i32) -> Result<Option<GenomeLoc>> {
        if loc == GenomeLoc::UNMAPPED {
            return Ok(None);
        }
        let record = self.byIndex(loc.index)?;
        let size = record.getSequenceLength();
        let start = loc.stop.wrapping_add(1);
        if start > size {
            return Ok(None);
        }
        let stop = loc.stop.wrapping_add(maxBasePairs).min(size);
        self.createGenomeLocWithIndex(record.getSequenceName(), record.getSequenceIndex(), start, stop, true)
            .map(Some)
    }

    pub fn createPaddedGenomeLoc(&mut self, loc: GenomeLoc, padding: i32) -> Result<Option<GenomeLoc>> {
        if loc == GenomeLoc::UNMAPPED || padding == 0 {
            return Ok(Some(loc));
        }
        let record = self.byIndex(loc.index)?;
        self.createGenomeLocOnContigWithIndex(
            record.getSequenceName(), loc.index, loc.start.wrapping_sub(padding), loc.stop.wrapping_add(padding),
        )
    }

    pub fn createGenomeLocOnContig(
        &mut self, name: &str, start: i32, stop: i32,
    ) -> Result<Option<GenomeLoc>> {
        let index = self.getContigIndex(Some(name))?;
        self.createGenomeLocOnContigWithIndex(Some(name), index, start, stop)
    }

    pub fn createGenomeLocOnContigWithIndex(
        &mut self, name: Option<&str>, index: i32, start: i32, stop: i32,
    ) -> Result<Option<GenomeLoc>> {
        let size = self.byIndex(index)?.getSequenceLength();
        let start = start.max(1);
        let stop = stop.min(size);
        if start > size || stop < 1 {
            return Ok(None);
        }
        self.createGenomeLocWithIndex(name, index, start, stop, false).map(Some)
    }
}
