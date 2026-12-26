//! OverhangFixingManager.java. Splice coordinates and read ends are inclusive.
//! Preserve the two passes, the initial read-group order, and mate updates.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error, writer_error},
    read_clipper_native::ReadClipper,
    read_coordinate_comparator_native::ReadCoordinateComparator,
    read_utils_native::{getSoftEnd, getSoftStart},
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    split_n_cigar_reads::repairSupplementaryTags,
};
use ruhtsjdk::htsjdk::samtools::{Cigar, FactorySAMFileWriter, SAMRecord, SAMTagValue};
use std::{cmp::Ordering, collections::{BTreeMap, HashMap}};

// Split reads retain the input sequence dictionary. Reuse the same
// GATK coordinate ordering as the other read walkers.
fn compare(first: &SAMRecord, second: &SAMRecord) -> HtsResult<Ordering> {
    let header = first.getHeader().or_else(|| second.getHeader())
        .ok_or_else(|| exception("java.lang.IllegalStateException", "Missing read header"))?;
    Ok(ReadCoordinateComparator {header}.compare(first, second))
}

const MAX_SPLICES_TO_KEEP: usize = 1000;

struct SplitRead {
    oldCigar: Option<Cigar>,
    oldStart: i32,
    read: SAMRecord,
    unclippedLoc: Option<(i32, i32)>,
}

impl SplitRead {
    fn new(read: SAMRecord, predictMate: bool) -> HtsResult<Self> {
        // The original CIGAR is only compared for the primary read on the
        // first pass. An owned copy is unnecessary for other family members.
        let oldCigar = if predictMate {
            Some(read.getCigar().map_err(sam_error)?.clone())
        } else { None };
        let oldStart = read.getAlignmentStart();
        let mut item = Self { oldCigar, oldStart, read, unclippedLoc: None };
        item.setRead()?;
        Ok(item)
    }

    fn setRead(&mut self) -> HtsResult<()> {
        if mapped(&self.read) {
            let start = getSoftStart(&self.read)?;
            let end = getSoftEnd(&self.read)?;
            if start < end { self.unclippedLoc = Some((start, end)); }
        }
        Ok(())
    }

    fn hasBeenOverhangClipped(&self) -> HtsResult<bool> {
        Ok(self.oldStart != self.read.getAlignmentStart()
            || self.oldCigar.as_ref() != Some(self.read.getCigar().map_err(sam_error)?))
    }
}

struct Splice {
    start: i32,
    end: i32,
    reference: Vec<u8>,
}

type Group = Vec<SplitRead>;

#[derive(Clone, Copy)]
pub(crate) struct Options {
    pub(crate) maxRecordsInMemory: i32,
    pub(crate) maxMismatchesInOverhang: i32,
    pub(crate) maxBasesInOverhang: i32,
    pub(crate) doNotFixOverhangs: bool,
    pub(crate) processSecondaryReads: bool,
}

impl Options {
    fn overhangingBasesMismatch(
        self, read: &[u8], readStartIndex: i32, readLength: i32,
        reference: &[u8], referenceStartIndex: i32, spanToTest: i32,
    ) -> HtsResult<bool> {
        if spanToTest < 1 || spanToTest > self.maxBasesInOverhang || spanToTest > readLength / 2 {
            return Ok(false);
        }
        let at = |s: &[u8], i: i32| s.get(i as usize).copied().ok_or_else(||
            exception("java.lang.ArrayIndexOutOfBoundsException",
                      format!("Index {i} out of bounds for length {}", s.len())));
        let mut mismatches = 0;
        for i in 0..spanToTest {
            if at(read, readStartIndex + i)? != at(reference, referenceStartIndex + i)? {
                mismatches += 1;
                if mismatches > self.maxMismatchesInOverhang { return Ok(true); }
            }
        }
        Ok(mismatches >= (spanToTest + 1) / 2)
    }

    fn fixSplit(self, split: &mut SplitRead, contig: &str, splice: &Splice) -> HtsResult<()> {
        let Some((start, end)) = split.unclippedLoc else { return Ok(()); };
        if end < splice.start || start > splice.end { return Ok(()); }
        let read = &mut split.read;
        if read.getReferenceName() != contig || (!self.processSecondaryReads && read.getFlags() & 0x100 != 0) {
            return Ok(());
        }
        let left = start > splice.start && end > splice.end;
        let right = end < splice.end && start < splice.start;
        if !left && !right { return Ok(()); }
        let readBasesLength = read.getCigar().map_err(sam_error)?.getCigarElements()
            .iter().filter(|e| e.getOperator().consumesReadBases() && !e.getOperator().isClipping())
            .fold(0i32, |n, e| n.wrapping_add(e.getLength()));
        let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
        let len = read.getReadLength();
        let (from, to) = if left {
            let overhang = splice.end - read.getAlignmentStart() + 1;
            if !self.overhangingBasesMismatch(bases, read.getAlignmentStart() - start, readBasesLength,
                &splice.reference, splice.reference.len() as i32 - overhang, overhang)?
            { return Ok(()); }
            (0, splice.end - start)
        } else {
            let overhang = end - splice.start + 1;
            let span = read.getAlignmentEnd().map_err(sam_error)? - splice.start + 1;
            if !self.overhangingBasesMismatch(bases, len - overhang, readBasesLength,
                &splice.reference, 0, span)?
            { return Ok(()); }
            (len - overhang, len - 1)
        };
        ReadClipper::softClipByReadCoordinates(read, from, to)?;
        split.setRead()
    }
}

pub(crate) struct OverhangFixingManager {
    options: Options,
    writer: FactorySAMFileWriter<'static>,
    referenceReader: ReferenceContext,
    waitingReadGroups: Vec<Group>,
    waitingReads: i32,
    outputToFile: bool,
    mateChangedReads: HashMap<String, (i32, String)>,
    spliceContig: String,
    splices: BTreeMap<(i32, i32), Splice>,
}

impl OverhangFixingManager {
    pub(crate) fn new(
        options: Options, writer: FactorySAMFileWriter<'static>, referenceReader: ReferenceContext,
    ) -> Self {
        Self { options, writer, referenceReader, waitingReadGroups: Vec::new(), waitingReads: 0,
            outputToFile: false, mateChangedReads: HashMap::new(), spliceContig: String::new(),
            splices: BTreeMap::new() }
    }

    pub(crate) fn addSplicePosition(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<()> {
        if self.options.doNotFixOverhangs { return Ok(()); }
        if self.spliceContig == contig && self.splices.contains_key(&(start, end)) { return Ok(()); }
        let reference = self.referenceReader.getWindowBases(contig, start, end)?.into_owned();
        if self.spliceContig != contig {
            self.spliceContig = contig.to_owned();
            self.splices.clear();
        }
        let splice = Splice { start, end, reference };
        // Each group is updated independently. Mutating an existing read in
        // the Java PriorityQueue does not reinsert or reorder that group.
        for group in &mut self.waitingReadGroups {
            for split in group { self.options.fixSplit(split, contig, &splice)?; }
        }
        self.splices.insert((start, end), splice);
        if self.splices.len() > MAX_SPLICES_TO_KEEP {
            for _ in 0..self.splices.len()/2 { self.splices.pop_first(); }
        }
        Ok(())
    }

    pub(crate) fn addReadGroup(&mut self, family: Vec<SAMRecord>) -> HtsResult<()> {
        let first = family.first().ok_or("readGroup added to manager is empty, which is not allowed")?;
        let different = self.waitingReadGroups.first().is_some_and(|group| {
            let previous = &group[0].read;
            mapped(first) && mapped(previous) && first.getReferenceName() != previous.getReferenceName()
        });
        if self.waitingReads >= self.options.maxRecordsInMemory || different {
            self.writeReads(if different { 0 } else { self.options.maxRecordsInMemory/2 })?;
        }
        let mut group = family.into_iter().enumerate()
            .map(|(i,read)| SplitRead::new(read, i == 0 && !self.outputToFile))
            .collect::<HtsResult<Group>>()?;
        for splice in self.splices.values() {
            for split in &mut group { self.options.fixSplit(split, &self.spliceContig, splice)?; }
        }
        self.waitingReads += group.len() as i32;
        self.offer(group)
    }

    // java.util.PriorityQueue uses its comparator only along the insertion
    // or removal path, choosing the left child for ties.
    fn offer(&mut self, group: Group) -> HtsResult<()> {
        let heap = &mut self.waitingReadGroups;
        let mut i = heap.len();
        heap.push(group);
        while i > 0 {
            let parent = (i-1)/2;
            if compare(&heap[i][0].read, &heap[parent][0].read)? != Ordering::Less { break; }
            heap.swap(i, parent);
            i = parent;
        }
        Ok(())
    }

    fn poll(&mut self) -> HtsResult<Group> {
        let heap = &mut self.waitingReadGroups;
        if heap.is_empty() {
            return Err(exception("java.lang.NullPointerException",
                "Cannot invoke \"java.util.List.size()\" because \"waitingGroup\" is null"));
        }
        let first = heap.swap_remove(0);
        let mut i = 0;
        while i < heap.len()/2 {
            let mut child = i*2+1;
            if child+1 < heap.len()
                && compare(&heap[child][0].read, &heap[child+1][0].read)? == Ordering::Greater
            { child += 1; }
            if compare(&heap[i][0].read, &heap[child][0].read)? != Ordering::Greater { break; }
            heap.swap(i, child);
            i = child;
        }
        Ok(first)
    }

    fn makeKey(read: &SAMRecord, first: bool, start: i32) -> String {
        format!("{}@{}@{start}", read.getReadName().unwrap_or("null"), u8::from(first))
    }

    pub(crate) fn setPredictedMateInformation(&self, read: &mut SAMRecord) -> HtsResult<()> {
        if !self.outputToFile || self.mateChangedReads.is_empty()
            || read.getReadLength() == 0 || read.getFlags() & 1 == 0
        { return Ok(()); }
        let mateStart = if read.getFlags() & 8 != 0 { 0 } else { read.getMateAlignmentStart() };
        let key = Self::makeKey(read, read.getFlags() & 64 != 0, mateStart);
        if let Some((start, cigar)) = self.mateChangedReads.get(&key) {
            read.setMateAlignmentStart(*start);
            if read.hasAttribute("MC").map_err(|e| exception(e.className(), e))? {
                read.setAttribute("MC", SAMTagValue::String(cigar.clone()))
                    .map_err(|e| exception(e.className(), e))?;
            }
        }
        Ok(())
    }

    fn writeReads(&mut self, target: i32) -> HtsResult<()> {
        while self.waitingReads > target {
            let group = self.poll()?;
            self.waitingReads -= group.len() as i32;
            if self.outputToFile {
                let mut reads = group.into_iter().map(|s| s.read).collect::<Vec<_>>();
                repairSupplementaryTags(&mut reads)?;
                for read in reads { self.writer.addAlignment(read).map_err(writer_error)?; }
            } else {
                let primary = &group[0];
                let read = &primary.read;
                if read.getFlags() & 0x100 == 0 && primary.hasBeenOverhangClipped()? && mapped(read) {
                    let key = Self::makeKey(read, read.getFlags() & 64 == 0, primary.oldStart);
                    self.mateChangedReads.insert(key,
                        (read.getAlignmentStart(), read.getCigar().map_err(sam_error)?.to_string()));
                }
            }
        }
        Ok(())
    }

    pub(crate) fn activateWriting(&mut self) -> HtsResult<()> {
        self.writeReads(0)?;
        self.splices.clear();
        self.outputToFile = true;
        Ok(())
    }

    pub(crate) fn closeTool(mut self) -> HtsResult<()> {
        self.writeReads(0)?;
        self.writer.close().map_err(writer_error)?;
        self.referenceReader.close()
    }
}
