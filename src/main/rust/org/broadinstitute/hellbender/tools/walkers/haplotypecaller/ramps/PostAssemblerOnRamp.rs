//! POST_ASSEMBLER_ON for the default, non-flow assembly model.
#![allow(non_snake_case)]
use crate::{
    assembler_off_ramp::StagedBam,
    cigar_utils::operation,
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    off_ramp_base::Info,
    on_ramp_base::OnRampBase,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{FactorySamReader, SamInputResource, SamReader, SamReaderFactory};
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{
    fs::File,
    io::{self, BufWriter},
    path::Path,
};

fn ioError(e: io::Error) -> Failure {
    exception("java.io.IOException", e)
}
fn invalid(e: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", e)
}
fn parse(s: &str) -> HtsResult<SimpleInterval> {
    SimpleInterval::parse(Some(s)).map_err(invalid)
}
fn number(s: &str) -> Failure {
    exception(
        "java.lang.NumberFormatException",
        format!("For input string: \"{s}\""),
    )
}

pub struct Region {
    pub activeSpan: SimpleInterval,
    pub paddedSpan: SimpleInterval,
    pub isActive: bool,
}
/// A checkpoint does not restore graphs or genotyping reads.
pub struct Assembly {
    pub paddedReferenceLoc: SimpleInterval,
    pub regionForGenotyping: Region,
    pub haplotypes: Vec<Haplotype>,
    pub fullReferenceWithPadding: Vec<u8>,
}
pub struct PostAssemblerOnRamp {
    // Declaration order closes the reader before deleting its private BAM/BAI.
    haplotypeReader: FactorySamReader<'static>,
    _files: StagedBam,
    input: OnRampBase,
}
impl PostAssemblerOnRamp {
    pub fn new(filename: &Path, tmpDir: &Path) -> HtsResult<Self> {
        Self::open(filename, tmpDir, ioError)
    }
    pub(crate) fn open(
        filename: &Path,
        tmpDir: &Path,
        onError: impl Fn(io::Error) -> Failure,
    ) -> HtsResult<Self> {
        let mut input = OnRampBase::new(filename).map_err(&onError)?;
        let files = StagedBam::new(tmpDir).map_err(&onError)?;
        for (name, path) in [
            ("haplotypes.bam", files.bam()),
            ("haplotypes.bai", files.bai()),
        ] {
            let target = File::create_new(path).map_err(&onError)?;
            input
                .copyEntry(None, name, BufWriter::new(target))
                .map_err(&onError)?;
        }
        let mut resource = SamInputResource::ofPath(files.bam());
        resource.indexPath(files.bai());
        let haplotypeReader = SamReaderFactory::makeDefault()
            .openResource(resource)
            .map_err(invalid)?;
        Ok(Self {
            haplotypeReader,
            _files: files,
            input,
        })
    }
    pub fn close(self) {}
    pub fn getOptionalAssemblyRegion(
        &self,
        loc: &SimpleInterval,
        name: &str,
    ) -> HtsResult<Option<Region>> {
        self.input
            .getRegion(loc, Some(name))
            .map_err(ioError)?
            .map(Self::parseAssemblyRegion)
            .transpose()
    }
    fn parseAssemblyRegion(obj: &Info) -> HtsResult<Region> {
        let activeSpan = parse(obj.getString("activeSpan").map_err(ioError)?)?;
        let paddedSpan = parse(obj.getString("paddedSpan").map_err(ioError)?)?;
        if !paddedSpan.contains(Some(&activeSpan)) {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Padded span must contain active span.",
            ));
        }
        Ok(Region {
            activeSpan,
            paddedSpan,
            isActive: true,
        })
    }

    /// Retains the name of the upstream method, including its spelling.
    pub fn getAssembyResult(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
        referenceReader: &mut ReferenceContext,
        flowAssemblyCollapseHKerSize: i32,
    ) -> HtsResult<Option<Assembly>> {
        let Some(obj) = self.input.getRegion(loc, Some(name)).map_err(ioError)? else {
            return Ok(None);
        };
        let haps = Self::readHaplotypes(&mut self.haplotypeReader, loc)?;
        let paddedReferenceLoc = parse(obj.getString("paddedReferenceLoc").map_err(ioError)?)?;
        let regionForGenotyping = Self::parseAssemblyRegion(
            obj.field("regionForGenotyping")
                .ok_or_else(|| invalid("Missing regionForGenotyping"))?,
        )?;
        // AssemblyResultSet.add preserves the first appearance, including
        // the source order of distinct haplotypes at equal coordinates.
        let mut referenceSeen = false;
        let mut haplotypes = Vec::with_capacity(haps.len());
        for h in haps {
            if haplotypes.contains(&h) {
                continue;
            }
            if h.isReference() {
                if referenceSeen {
                    return Err(exception("java.lang.IllegalStateException","the assembly-result-set already have a reference haplotype that is different"));
                }
                referenceSeen = true;
            }
            haplotypes.push(h);
        }
        let fullReferenceWithPadding = referenceReader
            .getWindowBases(
                paddedReferenceLoc.getContig(),
                paddedReferenceLoc.getStart(),
                paddedReferenceLoc.getEnd(),
            )?
            .into_owned();
        if flowAssemblyCollapseHKerSize > 0 {
            return Err(Failure(
                69,
                "POST_ASSEMBLER_ON requires the non-flow assembly model".into(),
            ));
        }
        Ok(Some(Assembly {
            paddedReferenceLoc,
            regionForGenotyping,
            haplotypes,
            fullReferenceWithPadding,
        }))
    }

    fn readHaplotypes(
        reader: &mut FactorySamReader<'static>,
        region: &SimpleInterval,
    ) -> HtsResult<Vec<Haplotype>> {
        let locStr = format!(
            "{}:{}-{}",
            region.getContig(),
            region.getStart(),
            region.getEnd()
        );
        let iter = reader
            .queryOverlappingSequence(region.getContig(), region.getStart(), region.getEnd())
            .map_err(invalid)?;
        let mut haplotypes = Vec::new();
        for item in iter {
            let record = item.map_err(invalid)?;
            let mut reference = false;
            let mut alignmentStartHapwrtRef = 0;
            let mut score = f64::NAN;
            if let Some(special) = record
                .getStringAttribute("XS")
                .map_err(|e| exception(e.className(), e))?
            {
                let mut parts = special.trim_end_matches(',').split(',');
                let mut field = || {
                    parts
                        .next()
                        .ok_or_else(|| invalid("Incomplete XS haplotype fields"))
                };
                let int = |s: &str| integer::parseInt(&JStr::from(s)).map_err(|_| number(s));
                reference = int(field()?)? != 0;
                let value = field()?;
                score = double::parseDouble(&JStr::from(value)).map_err(|_| number(value))?;
                alignmentStartHapwrtRef = int(field()?)?;
                // A padded haplotype can overlap multiple assembly regions.
                if field()? != locStr {
                    continue;
                }
            }
            let mut h = Haplotype::new(record.getReadBases().unwrap_or_default(), reference)?;
            h.setGenomeLocation(
                SimpleInterval::new(
                    record.getContig(),
                    record.getStart(),
                    record.getEnd().map_err(invalid)?,
                )
                .map_err(invalid)?,
            );
            let elements = record
                .getCigar()
                .map_err(invalid)?
                .getCigarElements()
                .iter()
                .map(|e| operation(e.getOperator().enumToCharacter(), e.getLength()))
                .collect::<Vec<_>>();
            h.setCigar(&elements)?;
            h.setAlignmentStartHapwrtRef(alignmentStartHapwrtRef);
            if !score.is_nan() {
                h.setScore(score);
            }
            haplotypes.push(h);
        }
        Ok(haplotypes)
    }
}
