//! Deterministic byte-level nucleotide utilities from GATK 4.7.0.0 BaseUtils.
#![allow(non_snake_case)] // Match the Java symbols used for source-level verification.

pub const BASES: [u8; 4] = *b"ACGT";
pub const BASE_CHARS: [char; 4] = ['A', 'C', 'G', 'T'];
pub const BASES_EXTENDED: [u8; 6] = *b"ACGTND";
pub const BASE_CHARS_EXTENDED: [char; 6] = ['A', 'C', 'G', 'T', 'N', 'D'];

#[repr(u8)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Base {
    A,
    C,
    G,
    T,
    N,
    D,
}

impl Base {
    /// Value of the Java enum field Base.base.
    pub const fn byte(self) -> u8 {
        BASES_EXTENDED[self as usize]
    }
}

pub fn isNBase(base: u8) -> bool {
    matches!(base, b'N' | b'n')
}

/// The wildcard has the same index as A in the upstream simple base map.
pub fn simpleBaseToBaseIndex(base: u8) -> i32 {
    match base.to_ascii_uppercase() {
        b'A' | b'*' => Base::A as i32,
        b'C' => Base::C as i32,
        b'G' => Base::G as i32,
        b'T' => Base::T as i32,
        _ => -1,
    }
}

pub fn extendedBaseToBaseIndex(base: u8) -> i32 {
    match base.to_ascii_uppercase() {
        b'N' => Base::N as i32,
        b'D' => Base::D as i32,
        _ => simpleBaseToBaseIndex(base),
    }
}

pub fn baseIndexToSimpleBase(index: i32) -> u8 {
    BASES.get(index as usize).copied().unwrap_or(b'.')
}

pub fn basesAreEqual(first: u8, second: u8) -> bool {
    simpleBaseToBaseIndex(first) == simpleBaseToBaseIndex(second)
}

pub fn isRegularBase(base: u8) -> bool {
    simpleBaseToBaseIndex(base) >= 0
}

pub fn isNucleotide(base: u8) -> bool {
    base != b'*' && isRegularBase(base)
}

pub fn isAllRegularBases(bases: &[u8]) -> bool {
    bases.iter().copied().all(isRegularBase)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BaseSubstitutionType {
    Transition,
    Transversion,
}

pub fn isTransition(first: u8, second: u8) -> bool {
    matches!(
        (simpleBaseToBaseIndex(first), simpleBaseToBaseIndex(second)),
        (0, 2) | (2, 0) | (1, 3) | (3, 1)
    )
}

pub fn SNPSubstitutionType(first: u8, second: u8) -> BaseSubstitutionType {
    if isTransition(first, second) {
        BaseSubstitutionType::Transition
    } else {
        BaseSubstitutionType::Transversion
    }
}

/// Preserve the case of A, C, G and T. Change ambiguities to uppercase N.
/// On failure the prefix preceding the first invalid byte has already been converted.
pub fn convertIUPACtoN(
    bases: &mut [u8],
    error_on_bad_reference_base: bool,
    ignore_first_byte: bool,
) -> Result<&mut [u8], String> {
    #[inline]
    fn convert(bases: &mut [u8], error_on_bad_reference_base: bool) -> Result<(), String> {
        for base in bases {
            match base.to_ascii_uppercase() {
                b'A' | b'C' | b'G' | b'T' => {}
                b'N' | b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => {
                    *base = b'N'
                }
                _ if error_on_bad_reference_base => {
                    return Err(format!("Bad input: We encountered a non-standard non-IUPAC base in the provided input sequence: '{}'", *base as i8));
                }
                _ => {}
            }
        }
        Ok(())
    }
    let start = usize::from(ignore_first_byte).min(bases.len());
    let (blocks, tail) = bases[start..].as_chunks_mut::<64>();
    for block in blocks {
        // All five uppercase symbols are already normalized. This fixed-size
        // reduction can be vectorized. The fallback writes in index order,
        // stopping at exactly the same invalid byte as the scalar pass.
        let mut simple = true;
        for &c in block.iter() {
            simple &= (c == b'A') | (c == b'C') | (c == b'G') | (c == b'T') | (c == b'N');
        }
        if !simple {
            convert(block, error_on_bad_reference_base)?;
        }
    }
    convert(tail, error_on_bad_reference_base)?;
    Ok(bases)
}

pub fn simpleComplement(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => base,
    }
}

pub fn simpleReverseComplement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().copied().map(simpleComplement).collect()
}

pub fn getComplement(base: u8) -> Result<u8, String> {
    if isNucleotide(base) {
        Ok(simpleComplement(base))
    } else if isNBase(base) {
        Ok(b'N')
    } else {
        let ch = char::from_u32(u32::from(base as i8 as u16)).expect("sign-extended Java byte");
        Err(format!(
            "base must be A, C, G or T. {ch} is not a valid base."
        ))
    }
}

pub const BASES_COMPARATOR: fn(&[u8], &[u8]) -> i32 = bases_comparator;

/// GATK compares Java signed byte values, then the lengths of matching prefixes.
pub fn bases_comparator(first: &[u8], second: &[u8]) -> i32 {
    for (&a, &b) in first.iter().zip(second) {
        if a != b {
            return i32::from(a as i8) - i32::from(b as i8);
        }
    }
    first.len().cmp(&second.len()) as i32
}

pub fn basesToIUPAC(first: u8, second: u8) -> u8 {
    // Java orders the original bytes before applying its case-insensitive index map.
    // Its final ambiguity-code branches compare the original bytes to uppercase bases.
    let (a, b) = if (first as i8) <= second as i8 {
        (first, second)
    } else {
        (second, first)
    };
    if !isRegularBase(a) || !isRegularBase(b) {
        return b'N';
    }
    if basesAreEqual(a, b) {
        return a;
    }
    match (a, b) {
        (b'A', b'C') => b'M',
        (b'A', b'G') => b'R',
        (b'A', _) => b'W',
        (b'C', b'G') => b'S',
        (b'C', _) => b'Y',
        _ => b'K',
    }
}

/// Java BaseUtils.HmerIterator, for arrays whose length fits a Java int.
pub struct HmerIterator<'a> {
    bases: &'a [u8],
    next_offset: i32,
}

impl<'a> HmerIterator<'a> {
    pub fn new(bases: &'a [u8]) -> Self {
        Self {
            bases,
            next_offset: 0,
        }
    }

    pub fn hasNext(&self) -> bool {
        i64::from(self.next_offset) < self.bases.len() as i64
    }

    /// Java evaluates nextOffset++ before checking the array bounds.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<(u8, usize), String> {
        let starting_offset = self.next_offset;
        self.next_offset = self.next_offset.wrapping_add(1);
        let base = *self.bases.get(starting_offset as usize).ok_or_else(|| {
            format!("java.lang.ArrayIndexOutOfBoundsException: Index {starting_offset} out of bounds for length {}", self.bases.len())
        })?;
        while self.hasNext() && self.bases[self.next_offset as usize] == base {
            self.next_offset += 1;
        }
        Ok((base, (self.next_offset - starting_offset) as usize))
    }
}

pub fn hmer_iterator(bases: &[u8]) -> impl Iterator<Item = (u8, usize)> + '_ {
    let mut iter = HmerIterator::new(bases);
    std::iter::from_fn(move || {
        iter.hasNext()
            .then(|| iter.next().expect("position within bases"))
    })
}

/// Allow a length difference in at most one homopolymer with matching run bases.
pub fn equalUpToHmerChange(first: &[u8], second: &[u8]) -> bool {
    compareHmers(first, second, |_| Ok::<_, std::convert::Infallible>(true)).unwrap()
}

/// The original Pair<Byte,Integer> compares its boxed lengths by identity.
/// For a matching length outside the JDK's mandatory cache, ask this JVM
/// directly. A larger configured Integer cache also applies here.
#[cfg(feature = "htsjdk-jni")]
pub fn equalUpToHmerChangeWithJvm(
    env: &mut jni::JNIEnv,
    first: &[u8],
    second: &[u8],
) -> crate::reference_types::HtsResult<bool> {
    compareHmers(first, second, |n| {
        if n <= 127 {
            return Ok(true);
        }
        env.with_local_frame(4, |env| {
            let mut value = || {
                env.call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[(n as i32).into()],
                )?
                .l()
            };
            let a = value()?;
            let b = value()?;
            Ok(env.is_same_object(a, b)?)
        })
    })
}

fn compareHmers<E>(
    first: &[u8],
    second: &[u8],
    mut same_box: impl FnMut(usize) -> Result<bool, E>,
) -> Result<bool, E> {
    let mut left = HmerIterator::new(first);
    let mut right = HmerIterator::new(second);
    let mut length_difference = false;
    while left.hasNext() && right.hasNext() {
        let (base1, count1) = left.next().expect("position within first sequence");
        let (base2, count2) = right.next().expect("position within second sequence");
        if base1 != base2 {
            return Ok(false);
        }
        if count1 != count2 || !same_box(count1)? {
            if length_difference {
                return Ok(false);
            }
            length_difference = true;
        }
    }
    Ok(left.hasNext() == right.hasNext())
}

// Alternate Rust spellings refer to the same functions.
pub use baseIndexToSimpleBase as base_index_to_simple_base;
pub use basesAreEqual as bases_are_equal;
pub use basesToIUPAC as bases_to_iupac;
pub use convertIUPACtoN as convert_iupac_to_n;
pub use equalUpToHmerChange as equal_up_to_hmer_change;
pub use extendedBaseToBaseIndex as extended_base_to_base_index;
pub use getComplement as get_complement;
pub use isAllRegularBases as is_all_regular_bases;
pub use isNBase as is_n_base;
pub use isNucleotide as is_nucleotide;
pub use isRegularBase as is_regular_base;
pub use isTransition as is_transition;
pub use simpleBaseToBaseIndex as simple_base_to_base_index;
pub use simpleComplement as simple_complement;
pub use simpleReverseComplement as simple_reverse_complement;
pub use SNPSubstitutionType as snp_substitution_type;
