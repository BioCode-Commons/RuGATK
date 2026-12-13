//! Deterministic byte-level nucleotide utilities from GATK 4.7.0.0 BaseUtils.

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
    pub const fn byte(self) -> u8 {
        BASES_EXTENDED[self as usize]
    }
}

pub fn is_n_base(base: u8) -> bool {
    matches!(base, b'N' | b'n')
}

/// The wildcard has the same index as A in the upstream simple base map.
pub fn simple_base_to_base_index(base: u8) -> i32 {
    match base.to_ascii_uppercase() {
        b'A' | b'*' => Base::A as i32,
        b'C' => Base::C as i32,
        b'G' => Base::G as i32,
        b'T' => Base::T as i32,
        _ => -1,
    }
}

pub fn extended_base_to_base_index(base: u8) -> i32 {
    match base.to_ascii_uppercase() {
        b'N' => Base::N as i32,
        b'D' => Base::D as i32,
        _ => simple_base_to_base_index(base),
    }
}

pub fn base_index_to_simple_base(index: i32) -> u8 {
    BASES.get(index as usize).copied().unwrap_or(b'.')
}

pub fn bases_are_equal(first: u8, second: u8) -> bool {
    simple_base_to_base_index(first) == simple_base_to_base_index(second)
}

pub fn is_regular_base(base: u8) -> bool {
    simple_base_to_base_index(base) >= 0
}

pub fn is_nucleotide(base: u8) -> bool {
    base != b'*' && is_regular_base(base)
}

pub fn is_all_regular_bases(bases: &[u8]) -> bool {
    bases.iter().copied().all(is_regular_base)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BaseSubstitutionType {
    Transition,
    Transversion,
}

pub fn is_transition(first: u8, second: u8) -> bool {
    matches!(
        (
            simple_base_to_base_index(first),
            simple_base_to_base_index(second)
        ),
        (0, 2) | (2, 0) | (1, 3) | (3, 1)
    )
}

pub fn snp_substitution_type(first: u8, second: u8) -> BaseSubstitutionType {
    if is_transition(first, second) {
        BaseSubstitutionType::Transition
    } else {
        BaseSubstitutionType::Transversion
    }
}

/// Preserve the case of A, C, G and T. Change ambiguities to uppercase N.
/// On failure the prefix preceding the first invalid byte has already been converted.
pub fn convert_iupac_to_n(
    bases: &mut [u8],
    error_on_bad_reference_base: bool,
    ignore_first_byte: bool,
) -> Result<&mut [u8], String> {
    for base in bases.iter_mut().skip(usize::from(ignore_first_byte)) {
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
    Ok(bases)
}

pub fn simple_complement(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => base,
    }
}

pub fn simple_reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().copied().map(simple_complement).collect()
}

pub fn get_complement(base: u8) -> Result<u8, String> {
    if is_nucleotide(base) {
        Ok(simple_complement(base))
    } else if is_n_base(base) {
        Ok(b'N')
    } else {
        let ch = char::from_u32(u32::from(base as i8 as u16)).expect("sign-extended Java byte");
        Err(format!(
            "base must be A, C, G or T. {ch} is not a valid base."
        ))
    }
}

/// GATK compares Java signed byte values, then the lengths of matching prefixes.
pub fn bases_comparator(first: &[u8], second: &[u8]) -> i32 {
    for (&a, &b) in first.iter().zip(second) {
        if a != b {
            return i32::from(a as i8) - i32::from(b as i8);
        }
    }
    first.len().cmp(&second.len()) as i32
}

pub fn bases_to_iupac(first: u8, second: u8) -> u8 {
    // Java orders the original bytes before applying its case-insensitive index map.
    // Its final ambiguity-code branches compare the original bytes to uppercase bases.
    let (a, b) = if (first as i8) <= second as i8 {
        (first, second)
    } else {
        (second, first)
    };
    if !is_regular_base(a) || !is_regular_base(b) {
        return b'N';
    }
    if bases_are_equal(a, b) {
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

/// Iterate consecutive runs of identical bytes (case-sensitive homopolymers).
pub fn hmer_iterator(bases: &[u8]) -> impl Iterator<Item = (u8, usize)> + '_ {
    bases.chunk_by(|a, b| a == b).map(|run| (run[0], run.len()))
}

/// Allow a length difference in at most one homopolymer with matching run bases.
pub fn equal_up_to_hmer_change(first: &[u8], second: &[u8]) -> bool {
    let mut left = hmer_iterator(first);
    let mut right = hmer_iterator(second);
    let mut length_difference = false;
    loop {
        match (left.next(), right.next()) {
            (None, None) => return true,
            (Some((a, n)), Some((b, m))) if a == b => {
                if n != m {
                    if length_difference {
                        return false;
                    }
                    length_difference = true;
                }
            }
            _ => return false,
        }
    }
}
