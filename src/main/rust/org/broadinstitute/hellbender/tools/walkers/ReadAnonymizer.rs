//! GATK 4.7.0.0 ReadAnonymizer. This reproduces the original per-read
//! transform, including its retention of names, soft clips and read groups.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error, writer_error},
    read_walker_native::{mapped, sam::SAMWriterReadWalker},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{Cigar, CigarElement, CigarOperator, FactorySAMFileWriter, SAMRecord, SAMTagValue},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

pub(crate) struct ReadAnonymizer {
    referenceContext: ReferenceContext,
    refQual: u8,
    useSimpleCigar: bool,
}

fn refQuality(args: &ParsedArguments<'_>) -> HtsResult<u8> {
    let raw = args.get("ref-base-quality").unwrap_or("60");
    let value = parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument ref-base-quality has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))?;
    if !(0..=60).contains(&value) {
        return Err(Failure(
            1,
            format!("Argument ref-base-quality has a bad value: {value}. allowed range [0, 60]."),
        ));
    }
    Ok(value as u8)
}

fn range(bases: &[u8], start: usize, length: usize) -> HtsResult<&[u8]> {
    bases.get(start..start + length).ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!(
                "Index {} out of bounds for length {}",
                start.max(bases.len()),
                bases.len()
            ),
        )
    })
}

impl ReadAnonymizer {
    fn anonymizeRead(&mut self, mut read: SAMRecord) -> HtsResult<SAMRecord> {
        use CigarOperator::*;
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        if !mapped(&read) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Invalid interval. Contig:null start:0 end:0",
            ));
        }
        let readBases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let readbaseQuals = read
            .tryGetBaseQualities()
            .map_err(sam_error)?
            .unwrap_or_default();
        let refBases = self
            .referenceContext
            .getBases(read.getReferenceName(), start, end)?;
        let cigar = read.getCigar().map_err(sam_error)?;
        let mut newReadBases = Vec::with_capacity(readBases.len());
        let mut newBaseQualities = Vec::with_capacity(readBases.len());
        let mut newCigar = Vec::with_capacity(cigar.getCigarElements().len());
        let mut readIndex = 0;
        let mut refIndex = 0;
        let mut currentNewCigarOp = None;
        let mut currentNewCigarOpCount: i32 = 0;
        let replacement = if self.useSimpleCigar { M } else { EQ };

        for element in cigar.getCigarElements() {
            let op = element.getOperator();
            let count = element.getLength();
            let len = count as usize;
            let iterCigarOp = match op {
                H | N | P => op,
                S | EQ => {
                    newReadBases.extend_from_slice(range(readBases, readIndex, len)?);
                    newBaseQualities.extend_from_slice(range(readbaseQuals, readIndex, len)?);
                    op
                }
                M => {
                    let reference = range(&refBases, refIndex, len)?;
                    let original = range(readBases, readIndex, len)?;
                    newReadBases.extend_from_slice(reference);
                    if let Some(qualities) = readbaseQuals.get(readIndex..readIndex + len) {
                        newBaseQualities.extend(
                            original
                                .iter()
                                .zip(reference)
                                .zip(qualities)
                                .map(|((&a, &b), &q)| if a == b { q } else { self.refQual }),
                        );
                    } else {
                        // With the matching-qualities filter disabled, the
                        // original accesses a quality only on matching bases.
                        for (i, (&a, &b)) in original.iter().zip(reference).enumerate() {
                            newBaseQualities.push(if a == b {
                                range(readbaseQuals, readIndex + i, 1)?[0]
                            } else {
                                self.refQual
                            });
                        }
                    }
                    replacement
                }
                X | D => {
                    newReadBases.extend_from_slice(range(&refBases, refIndex, len)?);
                    newBaseQualities.resize(newBaseQualities.len() + len, self.refQual);
                    replacement
                }
                I => {
                    // Do not break a run of identical output operators.
                    readIndex += len;
                    continue;
                }
            };
            if Some(iterCigarOp) != currentNewCigarOp {
                if let Some(previous) = currentNewCigarOp {
                    newCigar.push(CigarElement::new(currentNewCigarOpCount, previous)?);
                }
                currentNewCigarOp = Some(iterCigarOp);
                currentNewCigarOpCount = 0;
            }
            currentNewCigarOpCount = currentNewCigarOpCount.wrapping_add(count);
            if op.consumesReadBases() {
                readIndex += len;
            }
            if op.consumesReferenceBases() {
                refIndex += len;
            }
        }
        let last = currentNewCigarOp
            .ok_or_else(|| exception("java.lang.NullPointerException", "Missing CIGAR operator"))?;
        newCigar.push(CigarElement::new(currentNewCigarOpCount, last)?);
        read.setCigar(Cigar::fromCigarElements(newCigar));
        read.setReadBases(newReadBases);
        if let Some(&q) = newBaseQualities.iter().find(|&&q| q > i8::MAX as u8) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("Base quality score {} is invalid", q as i8),
            ));
        }
        read.setBaseQualities(newBaseQualities);

        // The adapter uses the RG attribute itself, even if its identifier
        // has no entry in the input header.
        // All other attributes are discarded. A deferred scalar BAM list
        // can supply RG directly without allocating nodes for those tags.
        // Fall back to the checked getter for CG, duplicate tags, arrays,
        // non-string RG or PG values, and all other unrecognized records.
        let readGroup = if let Some((group, _)) = read.pending_group_and_program() {
            group.map(|id| SAMTagValue::String(id.to_owned()))
        } else {
            match read
                .getAttribute("RG")
                .map_err(|e| exception(e.className(), e))?
            {
                Some(SAMTagValue::String(group)) => Some(SAMTagValue::String(group.clone())),
                None => None,
                Some(other) => {
                    let name = other.className();
                    return Err(exception("java.lang.ClassCastException", format!(
                        "class {name} cannot be cast to class java.lang.String ({name} and java.lang.String are in module java.base of loader 'bootstrap')"
                    )));
                }
            }
        };
        read.tryClearAttributes().map_err(sam_error)?;
        read.setAttribute("RG", readGroup)
            .map_err(|e| exception(e.className(), e))?;
        Ok(read)
    }
}

impl SAMWriterReadWalker for ReadAnonymizer {
    const TOOL: &'static str = "ReadAnonymizer";
    const DEFAULT_READ_FILTERS: &'static [&'static str] = &[
        "ValidAlignmentStartReadFilter",
        "ValidAlignmentEndReadFilter",
        "ReadLengthEqualsCigarLengthReadFilter",
        "SeqIsStoredReadFilter",
        "MatchingBasesAndQualsReadFilter",
        "MappedReadFilter",
        "AlignmentAgreesWithHeaderReadFilter",
    ];
    const PRESORTED: bool = false;
    const REQUIRES_REFERENCE: bool = true;
    const EXTRA_ARGS: &'static [Spec<'static>] = &[
        Spec::new("ref-base-quality", "ref-base-quality", false, false),
        Spec::new("use-simple-cigar", "use-simple-cigar", true, false),
    ];

    fn validate(args: &ParsedArguments<'_>) -> HtsResult<()> {
        refQuality(args).map(|_| ())
    }

    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let reference = HtsPath::new(args.get("reference").ok_or("Missing reference")?)
            .map_err(|e| Failure(2, e.to_string()))?;
        let path = reference.toPath().map_err(|e| Failure(2, e.to_string()))?;
        Ok(Self {
            referenceContext: ReferenceContext::new(path)?,
            refQual: refQuality(args)?,
            useSimpleCigar: args.get("use-simple-cigar") == Some("true"),
        })
    }

    fn apply(
        &mut self,
        writer: &mut FactorySAMFileWriter<'static>,
        read: SAMRecord,
    ) -> HtsResult<()> {
        let sanitizedRead = self.anonymizeRead(read)?;
        writer.addAlignment(sanitizedRead).map_err(writer_error)
    }
}
