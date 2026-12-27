//! Fixed-width encodings of structural-variant k-mers. As in GATK, the caller
//! supplies the width with each operation so it isn't stored with every key.
#![allow(non_snake_case)]

#[repr(i64)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum Base {
    A = 0,
    C = 1,
    G = 2,
    T = 3,
}

impl Base {
    pub const fn fromBits(bits: i64) -> Self {
        [Self::A, Self::C, Self::G, Self::T][(bits & 3) as usize]
    }

    // Java firstBase casts to int before indexing Base.values(). The high
    // bits may be nonzero for raw payloads or a mismatched caller width.
    pub(crate) fn fromJavaIndex(bits: i64) -> Result<Self, String> {
        let index = checkedIndex(bits as i32, 4)?;
        Ok([Self::A, Self::C, Self::G, Self::T][index])
    }

    pub const fn fromByte(byte: u8) -> Option<Self> {
        match byte {
            b'A' | b'a' => Some(Self::A),
            b'C' | b'c' => Some(Self::C),
            b'G' | b'g' => Some(Self::G),
            b'T' | b't' => Some(Self::T),
            _ => None,
        }
    }
}

fn checkedIndex(index: i32, length: i32) -> Result<usize, String> {
    if (0..length).contains(&index) {
        Ok(index as usize)
    } else {
        Err(format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
        ))
    }
}

pub trait SVKmer: Copy + Eq + Ord {
    fn successor(self, base: Base, kSize: i32) -> Self;
    fn predecessor(self, base: Base, kSize: i32) -> Self;
    fn reverseComplement(self, kSize: i32) -> Self;
    fn canonical(self, kSize: i32) -> Result<Self, &'static str>;
    fn firstBase(self, kSize: i32) -> Base;
    fn lastBase(self) -> Base;
    fn firstTrimer(self, kSize: i32) -> i32;
    fn lastTrimer(self) -> i32;
    fn toString(self, kSize: i32) -> String;
    fn hashCode(self) -> i32;
    fn compareTo(self, that: Self) -> i32 {
        self.cmp(&that) as i32
    }

    /// Use for external payloads whose encoding width has not been verified.
    fn checkedFirstBase(self, kSize: i32) -> Result<Base, String> {
        Ok(self.firstBase(kSize))
    }

    /// firstTrimer returns a raw int. Only its use as a DUST table index
    /// imposes the Java array bounds check.
    fn checkedFirstTrimerIndex(self, kSize: i32) -> Result<usize, String> {
        checkedIndex(self.firstTrimer(kSize), 64)
    }

    fn checkedToString(self, kSize: i32) -> Result<String, String> {
        if kSize < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {kSize}"));
        }
        Ok(self.toString(kSize))
    }
}

const fn reverseComplementByteValueAsLong(bIn: i32) -> i64 {
    let pairs =
        ((bIn & 3) << 6) | (((bIn >> 2) & 3) << 4) | (((bIn >> 4) & 3) << 2) | ((bIn >> 6) & 3);
    (!pairs & 0xff) as i64
}

const BYTEWISE_REVERSE_COMPLEMENT: [u8; 256] = {
    let mut table = [0; 256];
    let mut idx = 0;
    while idx < table.len() {
        table[idx] = reverseComplementByteValueAsLong(idx as i32) as u8;
        idx += 1;
    }
    table
};

#[inline]
pub(crate) fn reverseComplement(val: i64) -> i64 {
    i64::from_be_bytes(
        val.to_le_bytes()
            .map(|b| BYTEWISE_REVERSE_COMPLEMENT[b as usize]),
    )
}

#[inline]
pub(crate) fn mask(width: i32) -> i64 {
    1_i64.wrapping_shl(width as u32).wrapping_sub(1)
}

// The Java loop consumes two bits at a time with arithmetic right shifts.
// After 32 pairs there are only copies of the sign bit left.
#[cold]
fn writeSignExtension(value: i64, extra: i32, out: &mut String) {
    let base = if value < 0 { 'T' } else { 'A' };
    for _ in 0..extra {
        out.push(base);
    }
}

#[inline]
pub(crate) fn writeBases(value: i64, mut n: i32, out: &mut String) {
    if n > 32 {
        writeSignExtension(value, n - 32, out);
        n = 32;
    }
    for position in (0..n).rev() {
        let pair = value.wrapping_shr((position as u32).wrapping_mul(2)) & 3;
        out.push(b"ACGT"[pair as usize] as char);
    }
}
