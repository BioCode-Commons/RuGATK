//! Pileup correction with the original sample traversal and end-cluster suppression.
#![allow(non_snake_case)]
use crate::{
    alignment_cursor::{malformed, Cursor},
    cigar_utils::{operation, CigarElement},
    failure::HtsResult,
    mutect2_engine_native::PileupMath,
    nucleotide::Nucleotide,
    pileup_element::{CigarIndexError, PileupElement, PileupRead, PileupReadBases, PileupReadQualities},
    queryname_sam::{exception, sam_error},
    read_error_corrector_native::{CorrectedRead, ReadErrorCorrector},
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    read_walker_native::{library::read_group, mapped},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMRecordBuffer};
use std::collections::HashMap;

pub struct PileupReadErrorCorrector<'h> {
    logOddsThreshold: f64,
    header: &'h SAMFileHeader,
    altQualBuffer: Vec<i8>,
    math: PileupMath,
}
impl<'h> PileupReadErrorCorrector<'h> {
    pub fn new(logOddsThreshold: f64, header: &'h SAMFileHeader) -> Self {
        Self { logOddsThreshold, header, altQualBuffer: Vec::new(), math: PileupMath::default() }
    }
}

// Keep a full native PileupElement view rather than flattening CIGAR neighbours
// into base counts. It borrows the copied record until every edit is collected.
struct State<'r> {
    index: usize,
    record: &'r SAMRecord,
    cigar: Vec<CigarElement>,
    bases: Option<SAMRecordBuffer>,
    quals: Option<SAMRecordBuffer>,
    boundary: Option<i32>,
    cursor: Cursor,
    operator: Option<u8>,
}
impl<'r> State<'r> {
    fn new(index: usize, record: &'r SAMRecord) -> HtsResult<Self> {
        let cigar = record.getCigar().map_err(sam_error)?.getCigarElements().iter()
            .map(|e| operation(e.getOperator().enumToCharacter(), e.getLength())).collect();
        let mut result = Self { index, record, cigar, bases: record.getReadBasesBuffer(),
            quals: record.getBaseQualitiesBuffer(), boundary: None,
            cursor: Cursor::new(), operator: None };
        result.step()?;
        Ok(result)
    }
    fn length(&self) -> i32 { self.bases.as_ref().map_or(0, |b| b.as_slice().len()) as i32 }
    fn position(&self) -> i32 { self.record.getAlignmentStart().wrapping_add(self.cursor.genomeOffset) }
    fn step(&mut self) -> HtsResult<()> {
        let length = self.length();
        self.operator = self.cursor.stepForwardOnGenome(&self.cigar, length, |edge| {
            let end = match self.record.getAlignmentEnd() { Ok(end) => end, Err(e) => return sam_error(e) };
            let mut error = malformed(self.record.getReadName().unwrap_or("null"), self.record.getReferenceName(),
                self.record.getAlignmentStart(), end, &self.cigar, edge);
            error.2 = Some(format!("org.broadinstitute.hellbender.exceptions.UserException$MalformedRead: {}", error.1));
            error
        })?;
        Ok(())
    }
    fn element(&self, at: &Cursor) -> PileupElement<'_, Self> {
        PileupElement::new(self, at.readOffset, &self.cigar[at.currentCigarElementOffset as usize],
            at.currentCigarElementOffset, at.offsetIntoCurrentCigarElement)
    }
}
impl PileupRead for State<'_> {
    fn numCigarElements(&self) -> i32 { self.cigar.len() as i32 }
    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError> {
        self.cigar.as_slice().getCigarElement(index)
    }
}
impl PileupReadBases for State<'_> {
    fn getBase(&self, offset: i32) -> Result<u8, CigarIndexError> {
        let data = self.bases.as_ref().map_or(&[][..], SAMRecordBuffer::as_slice);
        data.get(offset as usize).copied().ok_or(CigarIndexError { index: offset, size: data.len() })
    }
}
impl PileupReadQualities for State<'_> {
    fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError> {
        let data = self.quals.as_ref().map_or(&[][..], SAMRecordBuffer::as_slice);
        data.get(offset as usize).map(|&x| x as i8).ok_or(CigarIndexError { index: offset, size: data.len() })
    }
}
fn array_error(e: CigarIndexError) -> crate::failure::Failure {
    exception("java.lang.ArrayIndexOutOfBoundsException", e)
}
fn cigar_error(e: CigarIndexError) -> crate::failure::Failure {
    exception("java.lang.IndexOutOfBoundsException", e)
}
fn reject_duplicates(reads: &[SAMRecord]) -> HtsResult<()> {
    let mut hashes: HashMap<i32, Vec<usize>> = HashMap::new();
    for (i, read) in reads.iter().enumerate() {
        let bucket = hashes.entry(read.hashCode().map_err(sam_error)?).or_default();
        for &j in bucket.iter() {
            if read.equals(&reads[j]).map_err(sam_error)? {
                let cigar = read.getCigar().map_err(sam_error)?;
                let label = if !mapped(read) || cigar.getCigarElements().is_empty() {
                    format!("{} UNMAPPED", read.getReadName().unwrap_or("null"))
                } else {
                    format!("{} {}:{}-{}", read.getReadName().unwrap_or("null"), read.getReferenceName(),
                        read.getAlignmentStart(), read.getAlignmentEnd().map_err(sam_error)?)
                };
                return Err(exception("java.lang.IllegalStateException",
                    format!("Duplicate key {label} (attempted merging values [] and [])")));
            }
        }
        bucket.push(i);
    }
    Ok(())
}

impl ReadErrorCorrector for PileupReadErrorCorrector<'_> {
    fn correctReads<'a>(&mut self, originalReads: &'a [SAMRecord]) -> HtsResult<Vec<CorrectedRead<'a>>> {
        let mut reads = originalReads.to_vec();
        let mut samples: Vec<_> = self.header.getReadGroups().iter().filter_map(|r| r.getSample()).collect();
        // ReadUtils.getSamplesFromHeader uses TreeSet<String> (UTF-16 order).
        samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        samples.dedup();
        // LIBS validates its sample list in its constructor, before the
        // correction-map collector can reject duplicate records.
        if samples.is_empty() && !reads.is_empty() {
            return Err(exception("java.lang.IllegalArgumentException", "samples list must not be empty"));
        }
        // The original toMap rejects equal records before the lazy iterator
        // consumes reads. Record equality, not QNAME, identifies duplicates.
        reject_duplicates(&reads)?;
        let mut active: Vec<Vec<State<'_>>> = (0..samples.len()).map(|_| Vec::new()).collect();
        let mut edits: Vec<Vec<(usize, u8)>> = vec![Vec::new(); reads.len()];
        let mut next = 0;
        loop {
            let first = active.iter().flat_map(|v| v.iter()).next();
            let (contig, position) = if let Some(first) = first {
                (first.record.getReferenceName().to_owned(), first.position())
            } else if let Some(read) = reads.get(next) {
                if !mapped(read) {
                    return Err(exception("java.lang.NullPointerException",
                        r#"Cannot invoke "String.equals(Object)" because the return value of "org.broadinstitute.hellbender.utils.read.GATKRead.getContig()" is null"#));
                }
                (read.getReferenceName().to_owned(), read.getAlignmentStart())
            } else { break };
            // Submit all reads at this start before creating sample states,
            // just as SamplePartitioner precedes addReadsToSample.
            let mut additions: Vec<Vec<usize>> = (0..samples.len()).map(|_| Vec::new()).collect();
            while let Some(read) = reads.get(next) {
                if !mapped(read) || read.getAlignmentStart() != position || read.getReferenceName() != contig { break; }
                let sample = self.header.getReadGroup(read_group(read)?).and_then(|rg| rg.getSample());
                let group = sample.and_then(|s| samples.iter().position(|&v| v == s)).ok_or_else(||
                    exception("java.lang.IllegalStateException", format!("Offered read with sample name {} to SamplePartitioner but this sample wasn't provided as one of possible samples at construction", sample.unwrap_or("null"))))?;
                additions[group].push(next);
                next += 1;
            }
            for (group, pending) in additions.into_iter().enumerate() {
                for index in pending {
                    let state = State::new(index, &reads[index])?;
                    if state.operator.is_some() { active[group].push(state); }
                }
            }
            let mut captured = Vec::new();
            for (sample, states) in active.iter_mut().enumerate() {
                for (index, state) in states.iter_mut().enumerate() {
                    if state.operator == Some(b'N') { continue; }
                    let boundary = match state.boundary {
                        Some(value) => value,
                        None => { let value = getAdaptorBoundary(state.record)?; state.boundary = Some(value); value }
                    };
                    if isBaseInsideAdaptor(state.record, boundary, position) || state.operator == Some(b'D') { continue; }
                    if state.cursor.readOffset == -1 || state.cursor.readOffset == state.length() {
                        return Err(exception("java.lang.IllegalStateException", "Cannot make a pileup element from an edge alignment state"));
                    }
                    captured.push((sample, index, state.cursor.clone()));
                }
            }
            // LIBS advances all states before delivering a column. Keep
            // exhausted records alive until their captured elements are read.
            for states in &mut active { for state in states { state.step()?; } }
            if !captured.is_empty() {
                let column: Vec<_> = captured.iter().map(|(s, i, cursor)| active[*s][*i].element(cursor)).collect();
                let mut counts = [0i64; 4];
                for pe in &column {
                    let base = Nucleotide::decode(pe.getBase().map_err(array_error)?);
                    if base.isStandard() { counts[base.ordinal()] += 1; }
                }
                // Stream.max keeps its first element on equality.
                let mut plurality = 0;
                for i in 1..4 { if counts[i] > counts[plurality] { plurality = i; } }
                let reference = Nucleotide::STANDARD_BASES[plurality].encodeAsByte();
                self.altQualBuffer.clear();
                let mut nRef = 0;
                for pe in &column {
                    if pe.getBase().map_err(array_error)? == reference { nRef += 1; }
                    else { self.altQualBuffer.push(pe.getQual().map_err(array_error)?); }
                }
                let odds = self.math.logLikelihoodRatio(nRef, &self.altQualBuffer, 1, None)?;
                if odds < self.logOddsThreshold {
                    for pe in &column {
                        if pe.getBase().map_err(array_error)? != reference
                            && !(pe.isDeletion() || pe.isBeforeInsertion().map_err(cigar_error)?
                                || pe.isAfterDeletionEnd().map_err(cigar_error)? || pe.isBeforeDeletionStart().map_err(cigar_error)?
                                || pe.isAfterInsertion().map_err(cigar_error)? || pe.isAfterSoftClip().map_err(cigar_error)?) {
                            edits[pe.getRead().index].push((pe.getOffset() as usize, reference));
                        }
                    }
                }
            }
            for states in &mut active { states.retain(|s| s.operator.is_some()); }
        }
        drop(active);
        for (read, corrections) in reads.iter_mut().zip(edits) {
            let mut bases = read.getReadBases().unwrap_or_default().to_vec();
            let mut qualities = read.getBaseQualities().unwrap_or_default().to_vec();
            let (first, last) = editRange(&corrections);
            for &(offset, base) in corrections.get(first..last).unwrap_or_default() {
                let size = bases.len();
                *bases.get_mut(offset).ok_or_else(|| array_error(CigarIndexError { index: offset as i32, size }))? = base;
                let size = qualities.len();
                *qualities.get_mut(offset).ok_or_else(|| array_error(CigarIndexError { index: offset as i32, size }))? = 30;
            }
            read.setReadBases(bases);
            read.setBaseQualities(qualities);
        }
        Ok(reads.into_iter().map(|r| CorrectedRead::Changed(Box::new(r))).collect())
    }
}
fn editRange(edits: &[(usize, u8)]) -> (usize, usize) {
    let size = edits.len();
    let mut first = 0;
    let mut n = 0;
    // Preserve the original strict n + 3 < size bound.
    while n + 3 < size && edits[n + 2].0 - edits[n].0 < 15 { first = n + 3; n += 1; }
    let mut last = size as isize - 1;
    let mut n = size as isize - 1;
    while n >= 2 && edits[n as usize].0 - edits[(n - 2) as usize].0 < 15 { last = n - 3; n -= 1; }
    (first, (last + 1).max(0) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue};
    use std::sync::Arc;
    fn header(sample: bool) -> Arc<SAMFileHeader> {
        let mut h = SAMFileHeader::new();
        h.addSequence(SAMSequenceRecord::new("chr", 1000).unwrap()).unwrap();
        if sample { let mut rg = SAMReadGroupRecord::new("RG1"); rg.setSample(Some("S")); h.addReadGroup(rg).unwrap(); }
        Arc::new(h)
    }
    fn read(header: &Arc<SAMFileHeader>, name: &str, base: u8) -> SAMRecord {
        let mut r = SAMRecord::new(header.clone()); r.setReadName(Some(name));
        r.setReferenceName("chr").unwrap(); r.setAlignmentStart(100); r.setFlags(0);
        r.setCigarString("1M"); r.setReadBases(vec![base]); r.setBaseQualities(vec![20]);
        r.setAttribute("RG", SAMTagValue::String("RG1".into())).unwrap(); r
    }
    #[test]
    fn hc_pileup_missing_sample_validation_precedes_duplicate_collector() {
        let h = header(false); let one = read(&h, "equal", b'A');
        let mut c = PileupReadErrorCorrector::new(10.0, &h);
        let input = [one.clone(), one];
        let result = c.correctReads(&input);
        let error = match result { Err(e) => e, Ok(_) => panic!("missing sample was accepted") };
        assert_eq!(error.1.lines().next().unwrap(), "java.lang.IllegalArgumentException: samples list must not be empty");
    }
    #[test]
    fn hc_pileup_edits_owned_copies_without_changing_input_or_other_quality() {
        let h = header(true); let input = vec![read(&h, "a", b'A'), read(&h, "b", b'A'), read(&h, "error", b'T')];
        let before: Vec<_> = input.iter().map(|r| r.getSAMString().unwrap()).collect();
        let mut c = PileupReadErrorCorrector::new(f64::INFINITY, &h);
        let output = c.correctReads(&input).unwrap();
        assert!(output.iter().all(|r| !r.isOriginal()));
        assert_eq!(output[2].getReadBases(), Some(&b"A"[..]));
        assert_eq!(output[2].getBaseQualities(), Some(&[30][..]));
        assert_eq!(output[0].getBaseQualities(), Some(&[20][..]));
        assert_eq!(before, input.iter().map(|r| r.getSAMString().unwrap()).collect::<Vec<_>>());
    }
    #[test]
    fn hc_pileup_end_cluster_bounds_preserve_source_asymmetry() {
        let e = |positions: &[usize]| positions.iter().map(|&p| (p, b'A')).collect::<Vec<_>>();
        assert_eq!(editRange(&e(&[])), (0, 0));
        assert_eq!(editRange(&e(&[0, 1])), (0, 2));
        assert_eq!(editRange(&e(&[0, 1, 2])), (0, 0));
        assert_eq!(editRange(&e(&[0, 1, 2, 30])), (3, 4));
        assert_eq!(editRange(&e(&[0, 30, 31, 32])), (0, 1));
        assert_eq!(editRange(&e(&[0, 15, 30])), (0, 3));
    }
}
