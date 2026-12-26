//! GATK LeftAlignIndels 4.7.0.0 with local SAM/BAM output.
#![allow(non_snake_case)]
use crate::{
    alignment_utils::leftAlignIndels,
    cigar_utils::operation,
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error, writer_error},
    read_walker_native::{mapped, sam::SAMWriterReadWalker},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{Cigar, CigarElement, CigarOperator, FactorySAMFileWriter, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) struct LeftAlignIndels {
    referenceContext: ReferenceContext,
    write_failed: bool,
}

impl SAMWriterReadWalker for LeftAlignIndels {
    const TOOL: &'static str = "LeftAlignIndels";
    const REQUIRES_REFERENCE: bool = true;

    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let reference = HtsPath::new(args.get("reference").ok_or("Missing reference")?)
            .map_err(|e| Failure(2, e.to_string()))?;
        let path = reference.toPath().map_err(|e| Failure(2, e.to_string()))?;
        Ok(Self {
            referenceContext: ReferenceContext::new(path)?,
            write_failed: false,
        })
    }

    fn writerFailed(&self) -> bool {
        self.write_failed
    }

    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        mut read: SAMRecord,
    ) -> HtsResult<()> {
        if !mapped(&read) || read.getCigarLength().map_err(sam_error)? <= 1 {
            return writer.addAlignment(read).map_err(|error| {
                self.write_failed = true;
                writer_error(error)
            });
        }
        let cigar = read.getCigar().map_err(sam_error)?;
        let refBases = self.referenceContext.getWindowBases(
            read.getReferenceName(),
            read.getAlignmentStart(),
            read.getAlignmentEnd().map_err(sam_error)?,
        )?;
        let bases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let elements = cigar.getCigarElements();
        let input = elements
            .iter()
            .map(|e| operation(e.getOperator().enumToCharacter(), e.getLength()))
            .collect::<Vec<_>>();
        let result = leftAlignIndels(&input, &refBases, bases, 0)?;
        let mut output = Vec::with_capacity(result.getCigar().len());
        for element in result.getCigar() {
            let op = CigarOperator::characterToEnum(i32::from(element.operator))
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
            output.push(CigarElement::new(element.length, op)?);
        }
        read.setCigar(Cigar::fromCigarElements(output));
        let shift = result.getLeadingDeletionBasesRemoved();
        if shift > 0 {
            let contig = read.getReferenceName().to_owned();
            let start = read.getAlignmentStart().wrapping_add(shift);
            read.setReferenceName(contig.as_str()).map_err(sam_error)?;
            read.setAlignmentStart(start);
            read.setReadUnmappedFlag(false);
        }
        writer.addAlignment(read).map_err(|error| {
            self.write_failed = true;
            writer_error(error)
        })
    }
}
