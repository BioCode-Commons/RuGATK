//! A partially determined haplotype for the PDHMM. The caller supplies
//! normalized events in encounter order, with determinedEvents already a set.
#![allow(non_snake_case)]
use crate::{
    cigar_builder::CigarBuilder,
    clipping_op_native::{converted, elements},
    failure::HtsResult,
    pileup_based_alleles::PileupEvent as Event,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{samtools::Cigar, variant::variantcontext::Allele};
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};
use std::fmt::Write;

pub struct PartiallyDeterminedHaplotype {
    allele: Allele,
    location: SimpleInterval,
    cigar: Cigar,
    alignmentStartHapwrtRef: i32,
    uniquenessValue: i32,
    alternateBases: Vec<u8>,
    constituentBuiltEvents: Vec<Event>,
    determinedEvents: Vec<Event>,
    determinedPosition: i32,
    determinedExtent: SimpleInterval,
}

impl PartiallyDeterminedHaplotype {
    pub const SNP: u8 = 1;
    pub const DEL_START: u8 = 2;
    pub const DEL_END: u8 = 4;
    pub const A: u8 = 8;
    pub const C: u8 = 16;
    pub const G: u8 = 32;
    pub const T: u8 = 64;
    pub const N: u8 = 128;

    /// The superclass constructor sets the sequence from base.getBases() as
    /// non-reference. Its initial alignment offset is overwritten at exit.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        base: &Allele,
        location: SimpleInterval,
        pdBytes: Vec<u8>,
        constituentEvents: Vec<Event>,
        determinedEvents: Vec<Event>,
        cigar: &Cigar,
        determinedPosition: i32,
        allEventsAtDeterminedLocus: &[Event],
        alignmentStartHapwrtRef: i32,
    ) -> HtsResult<Self> {
        let allele =
            Allele::new(base.getBases(), false).map_err(|e| exception(e.className(), e))?;
        let mut builder = CigarBuilder::new(false);
        for e in elements(cigar) {
            builder.add(e)?;
        }
        let normalized = converted(Ok(builder.make()?))?;
        if normalized.getReadLength() != allele.length() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "Read length {} not equal to the read length of the cigar {} {}",
                    allele.length(),
                    cigar.getReadLength(),
                    normalized.toString()
                ),
            ));
        }
        if base.length() as usize != pdBytes.len() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "pdBytes array must have same length as base haplotype.",
            ));
        }
        let (start, end) = if let Some((first, rest)) = allEventsAtDeterminedLocus.split_first() {
            rest.iter()
                .fold((first.start, first.getEnd()), |(start, end), e| {
                    (start.min(e.start), end.max(e.getEnd()))
                })
        } else {
            (determinedPosition, determinedPosition)
        };
        let determinedExtent = SimpleInterval::new(Some(location.getContig()), start, end)
            .map_err(|e| exception(e.class, e.message))?;
        Ok(Self {
            allele,
            location,
            cigar: normalized,
            alignmentStartHapwrtRef,
            uniquenessValue: 0,
            alternateBases: pdBytes,
            constituentBuiltEvents: constituentEvents,
            determinedEvents,
            determinedPosition,
            determinedExtent,
        })
    }
    pub fn getContig(&self) -> &str {
        self.location.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.location.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.location.getEnd()
    }
    pub fn getCigar(&self) -> &Cigar {
        &self.cigar
    }
    pub fn getAlignmentStartHapwrtRef(&self) -> i32 {
        self.alignmentStartHapwrtRef
    }
    pub fn getUniquenessValue(&self) -> i32 {
        self.uniquenessValue
    }
    pub fn setUniquenessValue(&mut self, value: i32) {
        self.uniquenessValue = value;
    }
    pub fn isReference(&self) -> bool {
        self.allele.isReference()
    }
    pub fn getBases(&self) -> &[u8] {
        self.allele.getBases()
    }
    pub fn getAlternateBases(&self) -> &[u8] {
        &self.alternateBases
    }
    pub fn getDisplayBases(&self) -> Vec<u8> {
        self.getBases()
            .iter()
            .zip(&self.alternateBases)
            .map(|(&base, &mask)| if mask & !7 != 0 { b'P' } else { base })
            .collect()
    }
    pub fn getDeterminedEvents(&self) -> &[Event] {
        &self.determinedEvents
    }
    pub fn getMaximumExtentOfSiteDeterminedAlleles(&self) -> &SimpleInterval {
        &self.determinedExtent
    }
    pub fn getDeterminedPosition(&self) -> i64 {
        i64::from(self.determinedPosition)
    }
    pub fn isPartiallyDetermined(&self) -> bool {
        true
    }

    pub fn equals(&self, other: &Self) -> bool {
        self.uniquenessValue == other.uniquenessValue
            && self.isReference() == other.isReference()
            && self.determinedPosition == other.determinedPosition
            && self.getBases() == other.getBases()
            && self.alternateBases == other.alternateBases
    }
    pub fn hashCode(&self) -> i32 {
        // Objects.hash(Arrays.hashCode(byte[]), Arrays.hashCode(byte[])).
        let hash = |bytes: &[u8]| {
            bytes.iter().fold(1i32, |h, &b| {
                h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
            })
        };
        31i32
            .wrapping_add(hash(self.getBases()))
            .wrapping_mul(31)
            .wrapping_add(hash(self.getAlternateBases()))
    }

    pub fn getDRAGENDebugEventString(offset: i32, event: &Event) -> String {
        let r = event.reference.length();
        let a = event.alternate.length();
        let pos = event
            .start
            .wrapping_sub(offset)
            .wrapping_add(i32::from(r > 1 && a == 1));
        let half = if r == 1 && a > 1 { ".5" } else { "" };
        format!("({pos}{half},Rlen={r},{})", event.alternate.toString())
    }

    pub fn toString(&self) -> String {
        let mut out = format!(
            "HapLen:{}, {}\nUnresolved Bases[{}] ",
            self.allele.length(),
            String::from_utf8_lossy(&self.getDisplayBases()),
            self.alternateBases.len()
        );
        out.push('[');
        for (i, &mask) in self.alternateBases.iter().enumerate() {
            if i != 0 {
                out.push_str(", ");
            }
            write!(out, "{}", mask as i8).expect("writing to String");
        }
        out.push_str("]\n");
        out.push_str(&self.cigar.toString());
        out.push(' ');
        for (i, event) in self.constituentBuiltEvents.iter().enumerate() {
            if i != 0 {
                out.push_str("->");
            }
            if self.determinedEvents.iter().any(|d| d.java_equals(event)) {
                out.push('*');
            }
            out.push_str(&Self::getDRAGENDebugEventString(self.getStart(), event));
        }
        out
    }

    pub fn getPDBytesForHaplotypes(refAllele: &Allele, altAllele: &Allele) -> HtsResult<Vec<u8>> {
        let same = altAllele.length() == refAllele.length();
        let size = refAllele.length() - i32::from(!same);
        if size < 0 {
            return Err(exception(
                "java.lang.NegativeArraySizeException",
                size.to_string(),
            ));
        }
        if size == 0 {
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            ));
        }
        let mut output = vec![0; size as usize];
        if same {
            output[0] = Self::SNP
                | match altAllele.getBases().first() {
                    Some(b'A') => Self::A,
                    Some(b'C') => Self::C,
                    Some(b'T') => Self::T,
                    Some(b'G') => Self::G,
                    None => {
                        return Err(exception(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            "Index 0 out of bounds for length 0",
                        ))
                    }
                    _ => {
                        return Err(exception(
                            "java.lang.RuntimeException",
                            "Found unexpected base in alt alleles",
                        ))
                    }
                };
        } else {
            // A one-base deletion starts and ends at the same position.
            output[0] |= Self::DEL_START;
            output[(size - 1) as usize] |= Self::DEL_END;
        }
        Ok(output)
    }
}
impl JavaEq for PartiallyDeterminedHaplotype {
    fn java_equals(&self, other: &Self) -> bool {
        self.equals(other)
    }
}
impl JavaHash for PartiallyDeterminedHaplotype {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
