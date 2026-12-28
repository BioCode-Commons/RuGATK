//! Sequence and alignment of a standard assembly haplotype.
#![allow(non_snake_case)]
use crate::{
    cigar_builder::CigarBuilder,
    cigar_utils::CigarElement,
    haplotype_event::{bases, invalid},
    haplotype_event_map::EventMap,
    instance_method::invoke,
    reference_types::{text, Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{objects::GlobalRef, JNIEnv};
use std::{cmp::Ordering, rc::Rc};

pub struct Haplotype {
    allele: Option<GlobalRef>,
    bases: Rc<Vec<u8>>,
    hash: std::cell::OnceCell<i32>,
    reference: bool,
    genomeLocation: Option<SimpleInterval>,
    eventMap: Option<Rc<EventMap>>,
    cigar: Option<Vec<CigarElement>>,
    alignmentStartHapwrtRef: i32,
    score: f64,
    isCollapsed: bool,
    uniquenessValue: i32,
    kmerSize: i32,
}

impl Haplotype {
    pub fn new(env: &mut JNIEnv, sequence: &[u8], isRef: bool) -> HtsResult<Self> {
        use crate::base_utils::{isNBase, isNucleotide};
        use ruhtsjdk::htsjdk::samtools::util::StringUtil;
        // SimpleAllele's ordinary case copies the input and uppercases the
        // private bytes. Its bases and display bytes then agree. Do not use
        // isRegularBase here, because that also accepts the '*' allele.
        let (allele, bases, reference) = if !sequence.is_empty()
            && sequence.len() <= i32::MAX as usize
            && sequence.iter().all(|&b| isNucleotide(b) || isNBase(b))
        {
            let mut bases = sequence.to_vec();
            StringUtil::toUpperCaseInPlace(&mut bases);
            (None, bases, isRef)
        } else {
            // Preserve HTSJDK's validation, diagnostics, no-call and symbolic
            // display semantics for all other constructor inputs.
            env.with_local_frame(8, |env| -> HtsResult<_> {
                let data = env.byte_array_from_slice(sequence)?;
                let simple = env.new_object(
                    "htsjdk/variant/variantcontext/SimpleAllele",
                    "([BZ)V",
                    &[(&data).into(), isRef.into()],
                )?;
                let bases = bases(env, &simple)?;
                let reference = invoke!(env, &simple, "isReference", "()Z", &[])?.z()?;
                Ok((Some(env.new_global_ref(simple)?), bases, reference))
            })?
        };
        Ok(Self {
            allele,
            bases: Rc::new(bases),
            hash: std::cell::OnceCell::new(),
            reference,
            genomeLocation: None,
            eventMap: None,
            cigar: None,
            alignmentStartHapwrtRef: 0,
            score: f64::NAN,
            isCollapsed: false,
            uniquenessValue: 0,
            kmerSize: 0,
        })
    }
    pub fn aligned(
        env: &mut JNIEnv,
        bases: &[u8],
        isRef: bool,
        offset: i32,
        cigar: &[CigarElement],
    ) -> HtsResult<Self> {
        let mut out = Self::new(env, bases, isRef)?;
        out.alignmentStartHapwrtRef = offset;
        out.setCigar(cigar)?;
        Ok(out)
    }
    // The location overload stores the supplied CIGAR without consolidation.
    pub fn atLocation(
        env: &mut JNIEnv,
        bases: &[u8],
        isRef: bool,
        loc: SimpleInterval,
        cigar: Option<Vec<CigarElement>>,
    ) -> HtsResult<Self> {
        let mut out = Self::new(env, bases, isRef)?;
        out.genomeLocation = Some(loc);
        out.cigar = cigar;
        Ok(out)
    }
    pub(crate) fn sharedBases(&self) -> Rc<Vec<u8>> {
        self.bases.clone()
    }
    pub fn getBases(&self) -> &[u8] {
        &self.bases
    }
    pub fn isReference(&self) -> bool {
        self.reference
    }
    pub fn getCigar(&self) -> Option<&[CigarElement]> {
        self.cigar.as_deref()
    }
    pub fn getGenomeLocation(&self) -> Option<&SimpleInterval> {
        self.genomeLocation.as_ref()
    }
    pub fn setGenomeLocation(&mut self, loc: SimpleInterval) {
        self.genomeLocation = Some(loc);
    }
    pub fn getContig(&self) -> Option<&str> {
        self.getGenomeLocation().map(SimpleInterval::getContig)
    }
    pub fn getStart(&self) -> Option<i32> {
        self.getGenomeLocation().map(SimpleInterval::getStart)
    }
    pub fn getEnd(&self) -> Option<i32> {
        self.getGenomeLocation().map(SimpleInterval::getEnd)
    }
    pub fn getAlignmentStartHapwrtRef(&self) -> i32 {
        self.alignmentStartHapwrtRef
    }
    pub fn setAlignmentStartHapwrtRef(&mut self, start: i32) {
        self.alignmentStartHapwrtRef = start;
    }
    pub fn getEventMap(&self) -> Option<&EventMap> {
        self.eventMap.as_deref()
    }
    pub fn setEventMap(&mut self, map: Option<EventMap>) {
        self.eventMap = map.map(Rc::new);
    }
    // Uncollapsing retains the existing event map until the caller replaces it.
    pub(crate) fn shareEventMap(&mut self, source: &Self) {
        self.eventMap.clone_from(&source.eventMap);
    }
    pub fn getScore(&self) -> f64 {
        self.score
    }
    pub fn setScore(&mut self, score: f64) {
        self.score = score;
    }
    pub fn getKmerSize(&self) -> i32 {
        self.kmerSize
    }
    pub fn setKmerSize(&mut self, size: i32) {
        self.kmerSize = size;
    }
    pub fn getUniquenessValue(&self) -> i32 {
        self.uniquenessValue
    }
    pub fn setUniquenessValue(&mut self, value: i32) {
        self.uniquenessValue = value;
    }
    pub fn isCollapsed(&self) -> bool {
        self.isCollapsed
    }
    pub fn setCollapsed(&mut self, collapsed: bool) {
        self.isCollapsed = collapsed;
    }
    pub fn isPartiallyDetermined(&self) -> bool {
        false
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.uniquenessValue == other.uniquenessValue
            && self.reference == other.reference
            && self.bases == other.bases
    }
    pub fn hashCode(&self, _env: &mut JNIEnv) -> HtsResult<i32> {
        // Arrays.hashCode(byte[]) starts at one and treats each byte as
        // signed. Only the private immutable bases participate in the hash.
        Ok(*self.hash.get_or_init(|| crate::kmer::byteHash(self.getBases(), 1)))
    }
    pub fn SIZE_AND_BASE_ORDER(&self, other: &Self) -> Ordering {
        self.bases
            .len()
            .cmp(&other.bases.len())
            .then_with(|| self.bases.cmp(&other.bases))
    }
    pub fn toString(&self, env: &mut JNIEnv) -> HtsResult<String> {
        if let Some(allele) = &self.allele {
            return env.with_local_frame(4, |env| text(env, allele, "getDisplayString"));
        }
        Ok(String::from_utf8(self.getBases().to_vec()).expect("ordinary ASCII haplotype"))
    }
    pub fn setCigar(&mut self, cigar: &[CigarElement]) -> HtsResult<()> {
        let mut builder = CigarBuilder::new(false);
        for &e in cigar {
            builder.add(e)?;
        }
        let normalized = builder.make()?;
        let length = normalized
            .iter()
            .filter(|e| e.consumes_read_bases)
            .fold(0i32, |n, e| n.wrapping_add(e.length));
        self.cigar = Some(normalized);
        if length != self.bases.len() as i32 {
            let desc = self
                .cigar
                .iter()
                .flatten()
                .map(|e| format!("{}{}", e.length, e.operator as char))
                .collect::<String>();
            return Err(invalid(&format!(
                "Read length {} not equal to the read length of the cigar {length} {desc}",
                self.bases.len()
            )));
        }
        Ok(())
    }
    pub fn getConsolidatedPaddedCigar(&self, padSize: i32) -> HtsResult<Vec<CigarElement>> {
        if padSize < 0 {
            return Err(invalid(&format!("padSize must be >= 0 but got {padSize}")));
        }
        let mut b = CigarBuilder::default();
        for &e in self
            .getCigar()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
        {
            b.add(e)?;
        }
        b.add(CigarElement {
            length: padSize,
            operator: b'M',
            consumes_read_bases: true,
            consumes_reference_bases: true,
        })?;
        b.make()
    }
}

impl Haplotype {
    /// Inclusive subinterval, in genomic coordinates. The one-argument Java
    /// overload passes false for ignoreRefState.
    pub fn trim<'a>(
        &self,
        env: &mut JNIEnv,
        loc: impl Into<Option<&'a SimpleInterval>>,
        ignoreRefState: bool,
    ) -> HtsResult<Option<Self>> {
        use crate::alignment_utils::{getBasesCoveringRefInterval, trimCigarByReference};
        let loc = loc.into().ok_or_else(|| invalid("Loc cannot be null"))?;
        let genome = self
            .genomeLocation
            .as_ref()
            .ok_or_else(|| invalid("Cannot trim a Haplotype without containing GenomeLoc"))?;
        if !genome.contains(Some(loc)) {
            return Err(invalid(&format!("Can only trim a Haplotype to a containing span.  My loc is {genome} but wanted trim to {loc}")));
        }
        let Some(cigar) = self.getCigar() else {
            return Err(invalid(&format!(
                "Cannot trim haplotype without a cigar {}",
                self.toString(env)?
            )));
        };
        let start = loc.getStart() - genome.getStart();
        let end = loc.getEnd() - genome.getStart();
        let Some(sequence) = getBasesCoveringRefInterval(start, end, self.getBases(), 0, cigar)?
        else {
            return Ok(None);
        };
        if sequence.is_empty() {
            return Ok(None);
        }
        let trimmed = trimCigarByReference(cigar, start, end)?;
        let elements = trimmed.getCigar();
        // Endpoint insertions have no corresponding base in the projected slice.
        let first = usize::from(!elements[0].consumes_reference_bases);
        let stop =
            elements.len() - usize::from(!elements[elements.len() - 1].consumes_reference_bases);
        if stop <= first {
            return Ok(None);
        }
        // setCigar uses CigarBuilder(false) on exactly the retained elements.
        let mut result = Self::new(env, sequence, !ignoreRefState && self.isReference())?;
        result.setCigar(&elements[first..stop])?;
        result.setGenomeLocation(loc.clone());
        result.setScore(self.getScore());
        result.setKmerSize(self.getKmerSize());
        result.setAlignmentStartHapwrtRef(start.wrapping_add(self.getAlignmentStartHapwrtRef()));
        Ok(Some(result))
    }

    /// Replace the requested reference span, returning a new unaligned
    /// haplotype. No alignment or event metadata is copied during insertion.
    pub fn insertAllele(
        &self,
        env: &mut JNIEnv,
        refAllele: &jni::objects::JObject,
        altAllele: &jni::objects::JObject,
        insertLocation: i32,
    ) -> HtsResult<Option<Self>> {
        use crate::read_utils::getReadIndexForReferenceCoordinateInCigar;
        let myBases = self.getBases();
        let refLength = invoke!(env, refAllele, "length", "()I", &[])?.i()?;
        let altLength = invoke!(env, altAllele, "length", "()I", &[])?.i()?;
        let start=self.getStart().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Locatable.getStart()\" because \"this.genomeLocation\" is null".into()))?;
        if refLength > altLength && insertLocation == start.wrapping_sub(1) {
            let Some(rest) = myBases.get((refLength - altLength) as usize..) else {
                return Ok(None);
            };
            return Self::new(env, rest, false).map(Some);
        }
        if insertLocation < start {
            return Ok(None);
        }
        let cigar=self.getCigar().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.Cigar.iterator()\" because \"cigar\" is null".into()))?;
        let Some((offset, op)) =
            getReadIndexForReferenceCoordinateInCigar(start, cigar, insertLocation)
        else {
            return Ok(None);
        };
        if !op.consumes_read_bases {
            return Ok(None);
        }
        let offset = offset as usize;
        let after = offset + refLength as usize;
        if after > myBases.len() {
            return Ok(None);
        }
        let alt = bases(env, altAllele)?;
        let mut sequence = Vec::with_capacity(myBases.len() - refLength as usize + alt.len());
        sequence.extend_from_slice(&myBases[..offset]);
        sequence.extend_from_slice(&alt);
        sequence.extend_from_slice(&myBases[after..]);
        Self::new(env, &sequence, false).map(Some)
    }
}
