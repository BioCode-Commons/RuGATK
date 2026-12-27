//! Query-name grouped alignments. Use the same one-group lookahead as the Java iterator.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hits_for_insert::HitsForInsert,
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator, SAMRecord, SAMRecordComparator,
    SAMRecordQueryNameComparator, SAMUtils,
};

pub struct MultiHitAlignedReadIterator<I, S = Box<dyn PrimaryAlignmentSelectionStrategy>> {
    input: Option<I>,
    peek: Option<SAMRecord>,
    primaryAlignmentSelectionStrategy: S,
    theNext: Option<HitsForInsert>,
}

impl<I: Iterator<Item = HtsResult<SAMRecord>>, S: std::ops::DerefMut>
    MultiHitAlignedReadIterator<I, S>
where
    S::Target: PrimaryAlignmentSelectionStrategy,
{
    pub fn new(querynameOrderIterator: I, primaryAlignmentSelectionStrategy: S) -> HtsResult<Self> {
        let mut this = Self {
            input: Some(querynameOrderIterator),
            primaryAlignmentSelectionStrategy,
            peek: None,
            theNext: None,
        };
        this.readMapped()?;
        this.advance()?;
        Ok(this)
    }
    pub fn close(&mut self) {
        self.input.take();
    }
    pub fn hasNext(&self) -> bool {
        self.theNext.is_some()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> HtsResult<HitsForInsert> {
        if !self.hasNext() {
            return Err(exception("java.util.NoSuchElementException", ""));
        }
        // A failure while reading the next group must precede delivery of this group.
        self.advance()?
            .ok_or_else(|| exception("java.util.NoSuchElementException", ""))
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(exception("java.lang.UnsupportedOperationException", ""))
    }
    fn readMapped(&mut self) -> HtsResult<()> {
        if let Some(input) = &mut self.input {
            for item in input.by_ref() {
                let rec = item?;
                if !rec.getReadUnmappedFlag()
                    && !SAMUtils::cigarMapsNoBasesToRef(rec.getCigar().map_err(sam_error)?)
                {
                    self.peek = Some(rec);
                    return Ok(());
                }
            }
        }
        self.peek = None;
        Ok(())
    }
    fn advance(&mut self) -> HtsResult<Option<HitsForInsert>> {
        let mut old = None;
        while self.peek.is_some() {
            let hits = self.nextMaybeEmpty()?;
            let any = hits.numHits() > 0;
            let previous = self.theNext.replace(hits);
            if old.is_none() {
                old = previous
            }
            if any {
                return Ok(old);
            }
        }
        Ok(old.or(self.theNext.take()))
    }
    fn nextMaybeEmpty(&mut self) -> HtsResult<HitsForInsert> {
        let mut hits = HitsForInsert::new();
        let mut paired = None;
        while let Some(mut rec) = self.peek.take() {
            self.readMapped()?;
            Self::replaceHardWithSoftClips(&mut rec)?;
            let next_same_name = if let Some(next) = self.peek.as_ref() {
                let cmp = SAMRecordQueryNameComparator::new()
                    .fileOrderCompare(&rec, next)
                    .map_err(sam_error)?;
                if cmp > 0 {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        format!(
                            "Underlying iterator is not queryname sorted: {} > {}",
                            rec.toString().map_err(sam_error)?,
                            next.toString().map_err(sam_error)?
                        ),
                    ));
                }
                cmp == 0
            } else {
                false
            };
            let is_paired = rec.getReadPairedFlag();
            if paired.is_some_and(|old| old != is_paired) {
                return Err(exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!(
                        "Got a mix of paired and unpaired alignments for read {}",
                        rec.getReadName().unwrap_or("null")
                    ),
                ));
            }
            paired = Some(is_paired);
            let supplemental = rec.getSupplementaryAlignmentFlag();
            if !is_paired || rec.getFirstOfPairFlag().map_err(sam_error)? {
                if supplemental {
                    hits.addSupplementalFirstOfPairOrFragment(rec)
                } else {
                    hits.addFirstOfPairOrFragment(rec)
                }
            } else if rec.getSecondOfPairFlag().map_err(sam_error)? {
                if supplemental {
                    hits.addSupplementalSecondOfPair(rec)
                } else {
                    hits.addSecondOfPair(rec)
                }
            } else {
                return Err(exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!(
                        "Read is marked as pair but neither first or second: {}",
                        rec.getReadName().unwrap_or("null")
                    ),
                ));
            }
            if !next_same_name {
                break;
            }
        }
        if hits.numHits() <= 1 {
            for side in [&mut hits.firstOfPairOrFragment, &mut hits.secondOfPair] {
                if let Some(Some(rec)) = side.first_mut() {
                    HitsForInsert::setHitIndex(rec, None)?;
                    rec.setSecondaryAlignment(false);
                }
            }
        } else {
            self.primaryAlignmentSelectionStrategy
                .pickPrimaryAlignment(&mut hits)?;
        }
        Ok(hits)
    }
    fn replaceHardWithSoftClips(rec: &mut SAMRecord) -> HtsResult<()> {
        if rec.getReadUnmappedFlag() {
            return Ok(());
        }
        let elements = rec.getCigar().map_err(sam_error)?.getCigarElements();
        let Some(first) = elements.first() else {
            return Ok(());
        };
        let clip = |e: &CigarElement| {
            if e.getOperator() == CigarOperator::H {
                e.getLength()
            } else {
                0
            }
        };
        let head = clip(first);
        let tail = if elements.len() > 1 {
            clip(&elements[elements.len() - 1])
        } else {
            0
        };
        if head.wrapping_add(tail) <= 0 {
            return Ok(());
        }
        let original = rec.getReadBases().unwrap_or_default();
        let len = (original.len() as i32)
            .wrapping_add(head)
            .wrapping_add(tail);
        if len < 0 {
            return Err(exception("java.lang.NegativeArraySizeException", len));
        }
        let mut bases = vec![b'N'; len as usize];
        let mut quals = vec![2u8; len as usize];
        let start = head as usize;
        bases[start..start + original.len()].copy_from_slice(original);
        let quality = rec.getBaseQualities().unwrap_or_default();
        if start + quality.len() > quals.len() {
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: last destination index {} out of bounds for byte[{}]",
                    start + quality.len(),
                    len
                ),
            ));
        }
        quals[start..start + quality.len()].copy_from_slice(quality);
        let mut modified = elements.to_vec();
        for (i, n) in [(0, head), (elements.len() - 1, tail)] {
            if n > 0 {
                modified[i] = CigarElement::new(n, CigarOperator::S)
                    .map_err(|e| exception("java.lang.IllegalArgumentException", e))?
            }
        }
        rec.setReadBases(bases);
        rec.setBaseQualities(quals);
        rec.setCigar(Cigar::fromCigarElements(modified));
        Ok(())
    }
}
