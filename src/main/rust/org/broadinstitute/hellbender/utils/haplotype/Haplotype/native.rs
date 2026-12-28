//! Assembly haplotypes before and after trimming. Event maps are constructed
//! separately from the resulting alignment. Trimming always clears a previous
//! uniqueness value, collapsed state and events.
#![allow(non_snake_case)]

use crate::{
    alignment_utils::{getBasesCoveringRefInterval, trimCigarByReference},
    cigar_builder::CigarBuilder,
    cigar_utils::CigarElement,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    vector_logless_pairhmm_native::Haplotype as LikelihoodHaplotype,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use std::{
    cmp::Ordering,
    hash::{Hash, Hasher},
};

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub struct Haplotype {
    allele: Allele,
    genomeLocation: Option<SimpleInterval>,
    cigar: Option<Vec<CigarElement>>,
    alignmentStartHapwrtRef: i32,
    score: f64,
    isCollapsed: bool,
    uniquenessValue: i32,
    kmerSize: i32,
}

impl Haplotype {
    pub fn getConsolidatedPaddedCigar(&self, padSize: i32) -> HtsResult<Vec<CigarElement>> {
        if padSize < 0 {
            return Err(invalid(format!("padSize must be >= 0 but got {padSize}")));
        }
        let mut builder = CigarBuilder::default();
        for &element in self
            .getCigar()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
        {
            builder.add(element)?;
        }
        builder.add(crate::cigar_utils::operation(b'M', padSize))?;
        builder.make()
    }
}

impl PartialEq for Haplotype {
    fn eq(&self, other: &Self) -> bool {
        self.asLikelihoodHaplotype() == other.asLikelihoodHaplotype()
    }
}
impl Eq for Haplotype {}
impl Hash for Haplotype {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.getBases().hash(state);
    }
}

impl Haplotype {
    pub fn new(bases: &[u8], isRef: bool) -> HtsResult<Self> {
        // Haplotype invokes the protected SimpleAllele constructor directly.
        let allele =
            Allele::new(bases, isRef).map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        Ok(Self {
            allele,
            genomeLocation: None,
            cigar: None,
            alignmentStartHapwrtRef: 0,
            score: f64::NAN,
            isCollapsed: false,
            uniquenessValue: 0,
            kmerSize: 0,
        })
    }
    /// java.util.Arrays.hashCode(byte[]). Uniqueness affects equality, not the hash.
    pub fn hashCode(&self) -> i32 {
        self.getBases().iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        })
    }
    pub fn getBases(&self) -> &[u8] {
        self.allele.getBases()
    }

    /// Haplotype.toString uses the display bases, including symbolic
    /// alleles. Borrow the ordinary WGS sequence without allocating.
    pub(crate) fn getDisplayString(&self) -> std::borrow::Cow<'_, str> {
        match std::str::from_utf8(self.allele.getDisplayBases()) {
            Ok(text) => std::borrow::Cow::Borrowed(text),
            Err(_) => std::borrow::Cow::Owned(self.allele.getDisplayString()),
        }
    }

    pub fn isReference(&self) -> bool {
        self.allele.isReference()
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
    pub fn getAlignmentStartHapwrtRef(&self) -> i32 {
        self.alignmentStartHapwrtRef
    }
    pub fn setAlignmentStartHapwrtRef(&mut self, start: i32) {
        self.alignmentStartHapwrtRef = start;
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
    pub fn setCollapsed(&mut self, value: bool) {
        self.isCollapsed = value;
    }

    pub fn asLikelihoodHaplotype(&self) -> LikelihoodHaplotype<'_> {
        LikelihoodHaplotype {
            bases: self.getBases(),
            reference: self.isReference(),
            uniquenessValue: self.uniquenessValue,
        }
    }
    pub fn SIZE_AND_BASE_ORDER(&self, other: &Self) -> Ordering {
        // Equal-length, non-symbolic allele bases are ASCII, in Java String order.
        self.getBases()
            .len()
            .cmp(&other.getBases().len())
            .then_with(|| {
                if self.allele.isNoCall() || other.allele.isNoCall() {
                    self.allele
                        .getBaseString()
                        .cmp(&other.allele.getBaseString())
                } else {
                    self.getBases().cmp(other.getBases())
                }
            })
    }
    pub fn setCigar(&mut self, cigar: &[CigarElement]) -> HtsResult<()> {
        let mut builder = CigarBuilder::new(false);
        for &element in cigar {
            builder.add(element)?;
        }
        let normalized = builder.make()?;
        let length = |elements: &[CigarElement]| {
            elements
                .iter()
                .filter(|e| e.consumes_read_bases)
                .fold(0i32, |n, e| n.wrapping_add(e.length))
        };
        let bases = length(&normalized);
        self.cigar = Some(normalized);
        if bases != self.allele.length() {
            let description = self
                .cigar
                .iter()
                .flatten()
                .map(|e| format!("{}{}", e.length, e.operator as char))
                .collect::<String>();
            return Err(invalid(format!(
                "Read length {} not equal to the read length of the cigar {} {description}",
                self.allele.length(),
                length(cigar)
            )));
        }
        Ok(())
    }

    pub fn trim<'a>(
        &self,
        loc: impl Into<Option<&'a SimpleInterval>>,
        ignoreRefState: bool,
    ) -> HtsResult<Option<Self>> {
        let loc = loc.into().ok_or_else(|| invalid("Loc cannot be null"))?;
        let genome = self
            .getGenomeLocation()
            .ok_or_else(|| invalid("Cannot trim a Haplotype without containing GenomeLoc"))?;
        if !genome.contains(Some(loc)) {
            return Err(invalid(format!("Can only trim a Haplotype to a containing span.  My loc is {genome} but wanted trim to {loc}")));
        }
        let cigar = self.getCigar().ok_or_else(|| {
            invalid(format!(
                "Cannot trim haplotype without a cigar {}",
                self.allele.getDisplayString()
            ))
        })?;
        let start = loc.getStart() - genome.getStart();
        let stop = loc.getEnd() - genome.getStart();
        let Some(bases) = getBasesCoveringRefInterval(start, stop, self.getBases(), 0, cigar)?
        else {
            return Ok(None);
        };
        if bases.is_empty() {
            return Ok(None);
        }
        let trimmed = trimCigarByReference(cigar, start, stop)?;
        let elements = trimmed.getCigar();
        // Insertions on either endpoint have no corresponding base in the
        // inclusive reference projection. Do not strip terminal deletions.
        let Some(first) = elements.first() else {
            return Err(Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            ));
        };
        let begin = usize::from(!first.consumes_reference_bases);
        let end =
            elements.len() - usize::from(!elements[elements.len() - 1].consumes_reference_bases);
        if end <= begin {
            return Ok(None);
        }
        let mut result = Self::new(bases, !ignoreRefState && self.isReference())?;
        result.setCigar(&elements[begin..end])?;
        result.setGenomeLocation(loc.clone());
        result.setScore(self.score);
        result.setKmerSize(self.kmerSize);
        result.setAlignmentStartHapwrtRef(self.alignmentStartHapwrtRef.wrapping_add(start));
        Ok(Some(result))
    }
}

impl Haplotype {
    /// Replace bases on this haplotype. The resulting allele deliberately has
    /// no inherited location, alignment, score, events or reference state.
    pub fn insertAllele(
        &self,
        refAllele: &Allele,
        altAllele: &Allele,
        insertLocation: i32,
    ) -> HtsResult<Option<Self>> {
        use crate::read_utils_native::getReadIndexForReferenceCoordinateInCigar;

        let bases = self.getBases();
        let start = self.getGenomeLocation().ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Locatable.getStart()\" because \"this.genomeLocation\" is null".into()))?.getStart();
        let refLength = refAllele.length();
        let altLength = altAllele.length();
        if refLength > altLength && insertLocation == start.wrapping_sub(1) {
            // The common anchor lies immediately before the haplotype.
            let Some(rest) = bases.get((refLength - altLength) as usize..) else {
                return Ok(None);
            };
            return Self::new(rest, false).map(Some);
        }
        if insertLocation < start {
            return Ok(None);
        }
        let cigar = self.getCigar().ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.Cigar.iterator()\" because \"cigar\" is null".into()))?;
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
        if after > bases.len() {
            return Ok(None);
        }
        let alt = altAllele.getBases();
        let mut sequence = Vec::with_capacity(bases.len() - refLength as usize + alt.len());
        sequence.extend_from_slice(&bases[..offset]);
        sequence.extend_from_slice(alt);
        sequence.extend_from_slice(&bases[after..]);
        Self::new(&sequence, false).map(Some)
    }
}
