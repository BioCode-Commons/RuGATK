//! IUPAC nucleotides and counts, in GATK enum declaration order.
#![allow(non_snake_case)]
#[repr(u8)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum Nucleotide {
    A,
    C,
    G,
    T,
    R,
    Y,
    S,
    W,
    K,
    M,
    B,
    D,
    H,
    V,
    N,
    X,
}
use Nucleotide::*;
const VALUES: [Nucleotide; 16] = [A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N, X];
const MASK: [u8; 16] = [1, 2, 4, 8, 5, 10, 6, 9, 12, 3, 14, 13, 11, 7, 15, 0];
const FROM_MASK: [Nucleotide; 16] = [X, A, C, M, G, R, S, V, T, W, Y, H, K, D, B, N];
const UPPER: [&str; 16] = [
    "A", "C", "G", "T", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N", "X",
];
const LOWER: [&str; 16] = [
    "a", "c", "g", "t", "r", "y", "s", "w", "k", "m", "b", "d", "h", "v", "n", "x",
];
const NULL_OBJECT: &str = "Null object is not allowed here.";

const fn decode_table() -> [Nucleotide; 256] {
    let mut table = [X; 256];
    let mut i = 0;
    while i < VALUES.len() {
        table[UPPER[i].as_bytes()[0] as usize] = VALUES[i];
        table[LOWER[i].as_bytes()[0] as usize] = VALUES[i];
        i += 1;
    }
    table[b'U' as usize] = T;
    table[b'u' as usize] = T;
    table
}
const BASE_TO_VALUE: [Nucleotide; 256] = decode_table();

struct Substitutions {
    complement: Nucleotide,
    transition: Nucleotide,
    transversion: Nucleotide,
}
const fn finalizeInitialization() -> [Substitutions; 16] {
    let mut table = [const {
        Substitutions {
            complement: X,
            transition: X,
            transversion: X,
        }
    }; 16];
    let mut i = 0;
    while i < 16 {
        let m = MASK[i];
        let complement = ((m & 1) << 3) | ((m & 8) >> 3) | ((m & 2) << 1) | ((m & 4) >> 1);
        let transition = ((m & 3) << 2) | ((m & 12) >> 2);
        let transversion = (if m & 5 != 0 { 10 } else { 0 }) | (if m & 10 != 0 { 5 } else { 0 });
        table[i] = Substitutions {
            complement: FROM_MASK[complement as usize],
            transition: FROM_MASK[transition as usize],
            transversion: FROM_MASK[transversion as usize],
        };
        i += 1;
    }
    table
}
const SUBSTITUTIONS: [Substitutions; 16] = finalizeInitialization();
impl Nucleotide {
    pub const U: Self = T;
    pub const ADENINE: Self = A;
    pub const CYTOSINE: Self = C;
    pub const GUANINE: Self = G;
    pub const THYMINE: Self = T;
    pub const URACIL: Self = T;
    pub const STRONG: Self = S;
    pub const WEAK: Self = W;
    pub const PURINE: Self = R;
    pub const PYRIMIDINE: Self = Y;
    pub const AMINO: Self = M;
    pub const KETO: Self = K;
    pub const ANY: Self = N;
    pub const INVALID: Self = X;
    pub const STANDARD_BASES: [Self; 4] = [A, C, G, T];
    pub fn values() -> [Self; 16] {
        VALUES
    }
    pub fn ordinal(self) -> usize {
        self as usize
    }
    pub fn encodeAsByte(self) -> u8 {
        self.encodeAsByteCase(true)
    }
    pub fn encodeAsByteCase(self, upperCase: bool) -> u8 {
        self.encodeAsStringCase(upperCase).as_bytes()[0]
    }
    pub fn encodeAsChar(self) -> u16 {
        self.encodeAsCharCase(true)
    }
    pub fn encodeAsCharCase(self, upperCase: bool) -> u16 {
        self.encodeAsByteCase(upperCase) as u16
    }
    pub fn encodeAsString(self) -> &'static str {
        self.encodeAsStringCase(true)
    }
    pub fn encodeAsStringCase(self, upperCase: bool) -> &'static str {
        if upperCase {
            UPPER[self.ordinal()]
        } else {
            LOWER[self.ordinal()]
        }
    }
    pub fn decode(base: u8) -> Self {
        BASE_TO_VALUE[base as usize]
    }
    pub fn decodeChar(ch: u16) -> Self {
        if ch < 128 {
            Self::decode(ch as u8)
        } else {
            X
        }
    }
    pub fn decodeSequence(sequence: Option<&[u16]>) -> Result<Self, &'static str> {
        let seq = sequence.ok_or("the input character sequence must not be null")?;
        match seq {
            [ch] => Ok(Self::decodeChar(*ch)),
            _ => Err("the input character sequence must be exactly one character long"),
        }
    }
    pub fn isStandard(self) -> bool {
        self.ordinal() < 4
    }
    pub fn isAmbiguous(self) -> bool {
        !self.isStandard() && self != X
    }
    pub fn isValid(self) -> bool {
        self != X
    }
    pub fn includes(self, other: Option<Self>) -> Result<bool, &'static str> {
        let other = other.ok_or(NULL_OBJECT)?;
        let mask = MASK[other.ordinal()];
        Ok(other != X && MASK[self.ordinal()] & mask == mask)
    }
    pub fn includesByte(self, b: u8) -> bool {
        let other = Self::decode(b);
        let mask = MASK[other.ordinal()];
        other != X && MASK[self.ordinal()] & mask == mask
    }
    pub fn intersect(self, other: Option<Self>) -> Result<Self, &'static str> {
        let other = other.ok_or("the other nucleotide cannot be null")?;
        Ok(FROM_MASK[(MASK[self.ordinal()] & MASK[other.ordinal()]) as usize])
    }
    pub fn intersectBytes(a: u8, b: u8) -> bool {
        MASK[Self::decode(a).ordinal()] & MASK[Self::decode(b).ordinal()] != 0
    }
    pub fn same(self, other: Option<Self>) -> bool {
        self != X && Some(self) == other
    }
    pub fn sameBytes(a: u8, b: u8) -> bool {
        Self::decode(a).same(Some(Self::decode(b)))
    }
    pub fn complement(self) -> Self {
        SUBSTITUTIONS[self.ordinal()].complement
    }
    pub fn complementByteCase(b: u8, upperCase: bool) -> u8 {
        let compl = Self::decode(b).complement();
        if compl != X {
            compl.encodeAsByteCase(upperCase)
        } else if upperCase {
            b.to_ascii_uppercase()
        } else {
            b.to_ascii_lowercase()
        }
    }
    pub fn complementByte(b: u8) -> u8 {
        let compl = Self::decode(b).complement();
        if compl == X {
            b
        } else {
            compl.encodeAsByteCase(b.is_ascii_uppercase())
        }
    }
    pub fn transition(self) -> Self {
        SUBSTITUTIONS[self.ordinal()].transition
    }
    pub fn transversion(self) -> Self {
        SUBSTITUTIONS[self.ordinal()].transversion
    }
    pub fn transversionStrong(self, strong: bool) -> Self {
        let group = if strong { S } else { W };
        FROM_MASK[(MASK[self.transversion().ordinal()] & MASK[group.ordinal()]) as usize]
    }
}
#[derive(Default)]
pub struct Counter {
    counts: [i64; 16],
}
impl Counter {
    pub fn new() -> Self {
        Self::default()
    }
    fn increment(&mut self, n: Nucleotide) {
        let c = &mut self.counts[n.ordinal()];
        *c = c.wrapping_add(1);
    }
    pub fn add(&mut self, n: Option<Nucleotide>) -> Result<(), &'static str> {
        self.increment(n.ok_or(NULL_OBJECT)?);
        Ok(())
    }
    pub fn addByte(&mut self, b: u8) {
        self.increment(Nucleotide::decode(b))
    }
    pub fn addChar(&mut self, ch: u16) {
        self.increment(Nucleotide::decodeChar(ch))
    }
    pub fn get(&self, n: Option<Nucleotide>) -> Result<i64, &'static str> {
        Ok(self.counts[n.ok_or(NULL_OBJECT)?.ordinal()])
    }
    pub fn addAll(&mut self, bases: Option<&[u8]>) -> Result<(), &'static str> {
        for &b in bases.ok_or(NULL_OBJECT)? {
            self.addByte(b);
        }
        Ok(())
    }
    pub fn addAllChars(&mut self, bases: Option<&[u16]>) -> Result<(), &'static str> {
        for &ch in bases.ok_or(NULL_OBJECT)? {
            self.addChar(ch);
        }
        Ok(())
    }
    pub fn addAllSequence(&mut self, bases: Option<&[u16]>) -> Result<(), &'static str> {
        self.addAllChars(bases)
    }
    pub fn clear(&mut self) {
        self.counts.fill(0);
    }
    pub fn sum(&self) -> i64 {
        // MathUtils.sum(long[]) accumulates in a Java int before returning a long.
        i64::from(
            self.counts
                .iter()
                .fold(0i32, |total, &n| total.wrapping_add(n as i32)),
        )
    }
}
