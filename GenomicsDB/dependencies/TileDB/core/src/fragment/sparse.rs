//! A zlib member for highly repetitive fixed-stride byte runs.
//! Every copy is justified by full byte equality against the preceding span.
//! A short, dense or incompressible field uses the existing general encoder.
use std::sync::OnceLock;

#[derive(Clone, Copy, Default)]
struct Code {
    val: u32,
    len: u32,
}
impl Code {
    fn new(val: u32, len: u32) -> Self {
        Self { val, len }
    }
    fn extend(self, other: Self) -> Self {
        Self {
            val: self.val | (other.val << self.len),
            len: self.len + other.len,
        }
    }
}
fn canonical<const N: usize>(lens: [u8; N]) -> [Code; N] {
    let mut counts = [0u32; 16];
    for &n in &lens {
        if n != 0 {
            counts[n as usize] += 1;
        }
    }
    let mut cursor = [0u32; 16];
    for i in 1..16 {
        cursor[i] = (cursor[i - 1] + counts[i - 1]) << 1;
    }
    let mut result = [Code::default(); N];
    for (i, &len) in lens.iter().enumerate() {
        if len != 0 {
            let next = &mut cursor[len as usize];
            result[i] = Code::new(next.reverse_bits() >> (32 - len), len.into());
            *next += 1;
        }
    }
    result
}
struct Writer<'a> {
    out: &'a mut Vec<u8>,
    bits: u64,
    count: u32,
}
impl Writer<'_> {
    #[inline]
    fn push(&mut self, c: Code) {
        self.bits |= u64::from(c.val) << self.count;
        self.count += c.len;
        if self.count >= 32 {
            self.out
                .extend_from_slice(&(self.bits as u32).to_le_bytes());
            self.bits >>= 32;
            self.count -= 32;
        }
    }
    fn finish(self) {
        self.out
            .extend_from_slice(&self.bits.to_le_bytes()[..self.count.div_ceil(8) as usize]);
    }
}
struct Book {
    header: Vec<u8>,
    tail: Code,
    code: [Code; 286],
    copy: [Code; 259],
}
impl Book {
    fn new(distance: u32, extra: u32, extra_width: u32) -> Self {
        // RFC 1951 dynamic Huffman block, tailored to long copies. The
        // literal/length tree is complete: 256/1024 + 3/64 + 26/128 + 1/2.
        // Each book has one distance symbol with a one-bit code.
        let mut literal = [10u8; 286];
        literal[256..259].fill(6);
        literal[259..285].fill(7);
        literal[285] = 1;
        let mut cl = [0u8; 19];
        for i in [0, 1, 6, 7] {
            cl[i] = 3;
        }
        cl[10] = 2;
        cl[16] = 2;
        Self::from_lengths(distance, extra, extra_width, literal, cl)
    }

    /// In low-entropy fixed-width data, the changed low byte may be
    /// followed by a copy covering the remaining bytes of the element.
    /// All literals retain a code even when absent in the sample.
    fn paired(first: u8, second: u8, stride: usize) -> Self {
        // Literal weights sum to 1/4 (252/4096 + 2/2048 + 1/8 + 1/16).
        // The length tree uses the other 3/4 (4/64 + 24/128 + 2/4).
        let mut literal = [12u8; 286];
        literal[usize::from(first)] = 3;
        literal[usize::from(second)] = 4;
        for length in literal[..4].iter_mut().filter(|x| **x == 12).take(2) {
            *length = 11;
        }
        literal[256..260].fill(6);
        literal[260..285].fill(7);
        // Symbols 261 and 265 cover seven and eleven bytes respectively.
        literal[if stride == 8 { 261 } else { 265 }] = 2;
        literal[285] = 2; // copy 258 bytes

        let mut cl = [0u8; 19];
        for i in [0, 1, 2] {
            cl[i] = 3;
        }
        for i in [3, 4, 6, 7, 11, 12] {
            cl[i] = 4;
        }
        cl[16] = 2;
        if stride == 8 {
            Self::from_lengths(5, 1, 1, literal, cl)
        } else {
            Self::from_lengths(6, 3, 2, literal, cl)
        }
    }

    fn from_lengths(
        distance: u32,
        extra: u32,
        extra_width: u32,
        literal: [u8; 286],
        cl: [u8; 19],
    ) -> Self {
        let mut distances = [0u8; 30];
        distances[distance as usize] = 1;
        let fixed = Code::new(extra << 1, 1 + extra_width);
        Self::from_tables(literal, cl, &distances[..=distance as usize], fixed)
    }

    fn from_tables(literal: [u8; 286], cl: [u8; 19], distances: &[u8], dist: Code) -> Self {
        let lengths = canonical(cl);
        let mut header = vec![0x78, 0x01];
        let mut w = Writer {
            out: &mut header,
            bits: 0,
            count: 0,
        };
        w.push(Code::new(5, 3));
        w.push(Code::new(29, 5));
        w.push(Code::new((distances.len() - 1) as u32, 5));
        let order = [
            16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
        ];
        let n = if cl[15] == 0 { 18 } else { 19 };
        w.push(Code::new((n - 4) as u32, 4));
        for &i in &order[..n] {
            w.push(Code::new(cl[i].into(), 3));
        }
        let mut run = |symbol: usize, count: usize| {
            w.push(lengths[symbol]);
            let mut left = count - 1;
            while left >= 3 {
                let n = left.min(6);
                w.push(lengths[16]);
                w.push(Code::new((n - 3) as u32, 2));
                left -= n;
            }
            for _ in 0..left {
                w.push(lengths[symbol]);
            }
        };
        for alphabet in [&literal[..], distances] {
            let mut start = 0;
            while start < alphabet.len() {
                let mut end = start + 1;
                while end < alphabet.len() && alphabet[end] == alphabet[start] {
                    end += 1;
                }
                run(usize::from(alphabet[start]), end - start);
                start = end;
            }
        }
        let tail = Code::new(w.bits as u32, w.count);
        let code = canonical(literal);
        let mut copy = [Code::default(); 259];
        let mut l = 3;
        for sym in 257usize..285 {
            let n = ((sym - 257) / 4).saturating_sub(1);
            for i in 0..1 << n {
                if l >= 258 {
                    break;
                }
                copy[l] = code[sym].extend(Code::new(i, n as u32)).extend(dist);
                l += 1;
            }
        }
        copy[258] = code[285].extend(dist);
        Self {
            header,
            tail,
            code,
            copy,
        }
    }
}
#[inline]
fn same(a: &[u8], b: &[u8]) -> usize {
    let mut i = 0;
    while i + 64 <= a.len() && a[i..i + 64] == b[i..i + 64] {
        i += 64;
    }
    while i + 8 <= a.len() {
        let x = u64::from_le_bytes(a[i..i + 8].try_into().unwrap())
            ^ u64::from_le_bytes(b[i..i + 8].try_into().unwrap());
        if x != 0 {
            return i + (x.trailing_zeros() as usize >> 3);
        }
        i += 8;
    }
    while i < a.len() && a[i] == b[i] {
        i += 1;
    }
    i
}
pub fn compress(input: &[u8], out: &mut Vec<u8>, stride: usize) -> Option<usize> {
    if input.len() < 2048 {
        return None;
    }
    if stride == 16 {
        return counters(input, out);
    }
    let paired;
    let refbook = match stride {
        4 => {
            static B: OnceLock<Book> = OnceLock::new();
            B.get_or_init(|| Book::new(3, 0, 0))
        }
        8 | 12 => {
            // Ignore the first value, which may contain an absolute
            // offset. Nearly constant tiles keep the original long-copy
            // book and avoid per-tile header construction.
            let first = input[stride];
            let second = input[2 * stride..]
                .iter()
                .step_by(stride)
                .take(512)
                .copied()
                .find(|&byte| byte != first);
            if let Some(second) = second {
                paired = Book::paired(first, second, stride);
                &paired
            } else if stride == 8 {
                static B: OnceLock<Book> = OnceLock::new();
                B.get_or_init(|| Book::new(5, 1, 1))
            } else {
                static B: OnceLock<Book> = OnceLock::new();
                B.get_or_init(|| Book::new(6, 3, 2))
            }
        }
        _ => return None,
    };
    out.clear();
    out.extend_from_slice(&refbook.header);
    let mut w = Writer {
        out,
        bits: refbook.tail.val.into(),
        count: refbook.tail.len,
    };
    for &x in &input[..stride] {
        w.push(refbook.code[x as usize]);
    }
    let mut i = stride;
    // Stop early on dense tiles. A fallback re-encodes the full input,
    // regardless of how many literal or copy codes were already emitted.
    let divisor = if stride == 8 { 40 } else { 54 };
    let limit = input.len() / divisor + 48;
    while i < input.len() {
        if w.out.len() > limit {
            return None;
        }
        let mut n = same(&input[i..], &input[i - stride..]);
        if n < 3 {
            w.push(refbook.code[input[i] as usize]);
            i += 1;
            continue;
        }
        while n >= 258 {
            w.push(refbook.copy[258]);
            n -= 258;
            i += 258;
        }
        if n >= 3 {
            w.push(refbook.copy[n]);
            i += n;
        }
    }
    w.push(refbook.code[256]);
    w.finish();
    out.extend_from_slice(&libdeflater::adler32(input).to_be_bytes());
    Some(out.len())
}

// Single-row coordinates are little-endian pairs of row and column
// deltas. A non-unit column delta often precedes a run of unit steps.
// Record the most recent start of each such suffix. These are hints only.
// Every copy is verified against the actual input, including the row bytes.
struct CounterBook {
    lengths: Book,
    distance: [Code; 2049],
}

impl CounterBook {
    fn new() -> Self {
        // A complete RFC 1951 alphabet biased toward small integer gaps
        // and copy lengths of 15, 31, 47, ... bytes. Every byte and every
        // length is legal, including values outside this common pattern.
        let mut literal = [12u8; 286];
        literal[..4].copy_from_slice(&[7, 5, 3, 4]);
        for (a, b, n) in [
            (4, 7, 5),
            (7, 11, 6),
            (11, 17, 7),
            (17, 26, 8),
            (26, 41, 9),
            (41, 66, 10),
            (66, 137, 11),
        ] {
            literal[a..b].fill(n);
        }
        literal[266..].copy_from_slice(&[
            6, 5, 12, 12, 12, 6, 3, 12, 3, 12, 5, 6, 6, 7, 7, 7, 8, 8, 8, 8,
        ]);
        let distances = [
            12, 12, 12, 12, 11, 11, 11, 2, 11, 1, 4, 5, 5, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 8, 8, 8,
            8, 8, 11, 11,
        ];
        Self::for_tables(literal, distances)
    }
    fn for_pairs() -> Self {
        // A complete code tree favoring aligned 16- and 32-byte copies.
        let mut literal = [11u8; 286];
        literal[..16].fill(9);
        literal[240..256].fill(9);
        literal[0] = 5;
        literal[1] = 6;
        literal[255] = 5;
        literal[256..].copy_from_slice(&[
            11, 11, 11, 11, 11, 8, 11, 11, 11, 11, 8, 1, 11, 11, 11, 11, 3, 11, 4, 11, 5, 7, 8, 9,
            9, 9, 10, 10, 11, 9,
        ]);
        let distances = [
            10, 10, 10, 10, 10, 10, 10, 3, 10, 3, 4, 4, 3, 4, 4, 4, 4, 4, 5, 5, 5, 6, 6, 7, 6, 7,
            7, 7, 8, 8,
        ];
        Self::for_tables(literal, distances)
    }
    fn for_tables(literal: [u8; 286], distances: [u8; 30]) -> Self {
        let mut cl = [0u8; 19];
        cl[..16].fill(5);
        cl[16] = 1;
        let lengths = Book::from_tables(literal, cl, &distances, Code::default());
        let codes = canonical(distances);
        // Each possible distance is an integral number of 16-byte pairs.
        // DEFLATE allows up to 32 KiB of matching history.
        let mut distance = [Code::default(); 2049];
        for (i, slot) in distance.iter_mut().enumerate().skip(1) {
            let offset = (i * 16 - 1) as u32;
            let extra = 30 - offset.leading_zeros();
            let symbol = (offset >> extra) + extra * 2;
            *slot = codes[symbol as usize].extend(Code::new(offset & ((1 << extra) - 1), extra));
        }
        Self { lengths, distance }
    }

    #[inline]
    fn emit(&self, w: &mut Writer<'_>, size: usize, offset: usize) {
        debug_assert!((3..=258).contains(&size));
        debug_assert!((16..=32768).contains(&offset) && offset % 16 == 0);
        w.push(self.lengths.copy[size]);
        w.push(self.distance[offset / 16]);
    }
}

fn counters(input: &[u8], out: &mut Vec<u8>) -> Option<usize> {
    if input.len() % 16 != 0 || input.len() < 2048 {
        return None;
    }
    static TABLE: OnceLock<CounterBook> = OnceLock::new();
    let table = TABLE.get_or_init(CounterBook::new);
    let code = &table.lengths;
    out.clear();
    out.extend_from_slice(&code.header);
    let mut w = Writer {
        out,
        bits: code.tail.val.into(),
        count: code.tail.len,
    };
    // Copy the initial pair and next row literally. Each group thereafter
    // contains a column followed by the next row, with a short tail.
    for &x in &input[..24] {
        w.push(code.code[usize::from(x)])
    }
    let mut i = 24;
    let mut last = [0usize; 16];
    let limit = input.len() / 16;
    while i + 16 <= input.len() {
        if w.out.len() > limit {
            return None;
        }
        let start = i;
        let pair = u128::from_le_bytes(input[i..i + 16].try_into().unwrap());
        if pair >> 64 != 0 {
            return None;
        }
        let n = ((128 - pair.leading_zeros()).div_ceil(8) as usize).max(1);
        for &x in &input[i..i + n] {
            w.push(code.code[usize::from(x)])
        }
        i += n;
        let mut end = start + 16;
        while end + 16 <= input.len()
            && u128::from_le_bytes(input[end..end + 16].try_into().unwrap()) == 1
        {
            end += 16;
        }
        // The leading zero suffix plus at most 15 unit pairs fits a
        // single DEFLATE length symbol. Try the longest matches first.
        let count = ((end - start - 16) / 16).min(15);
        for k in (1..=count).rev() {
            let prev = last[k];
            let len = 16 + k * 16 - n;
            if prev != 0
                && start - prev <= 32768
                && input[prev + n..prev + n + len] == input[i..i + len]
            {
                table.emit(&mut w, len, start - prev);
                i += len;
                break;
            }
        }
        while i < end {
            let len = same(&input[i..end], &input[i - 16..]).min(258);
            if len >= 3 {
                table.emit(&mut w, len, 16);
                i += len;
            } else {
                w.push(code.code[usize::from(input[i])]);
                i += 1;
            }
        }
        for k in 1..=count {
            last[k] = end - (k + 1) * 16
        }
    }
    for &x in &input[i..] {
        w.push(code.code[usize::from(x)])
    }
    w.push(code.code[256]);
    w.finish();
    out.extend_from_slice(&libdeflater::adler32(input).to_be_bytes());
    (out.len() <= limit).then_some(out.len())
}

// Multi-row tiles repeat small pairs of signed row and unsigned column
// deltas. Remember the latest one- and two-pair starts in bounded tables.
// A table hit only suggests a distance. Every copied byte must match.
pub(super) fn row_pairs(input: &[u8], out: &mut Vec<u8>) -> Option<usize> {
    if input.len() < 2048 || input.len() % 16 != 0 || input.len() > u32::MAX as usize {
        return None;
    }
    static TABLE: OnceLock<CounterBook> = OnceLock::new();
    let table = TABLE.get_or_init(CounterBook::for_pairs);
    let code = &table.lengths;
    out.clear();
    out.extend_from_slice(&code.header);
    let mut w = Writer {
        out,
        bits: code.tail.val.into(),
        count: code.tail.len,
    };
    let mut one = [0u32; 4096];
    let mut two = [0u32; 4096];
    let mut column = [0u32; 32];
    let value = |i: usize| u128::from_le_bytes(input[i..i + 16].try_into().unwrap());
    let key = |i: usize| ((input[i] as usize & 127) << 5) | (input[i + 8] as usize & 31);
    let column_key = |i: usize| ((input[i + 8] as usize & 15) << 1) | (input[i + 7] >> 7) as usize;
    let double = |a: usize, b: usize| {
        (a.wrapping_mul(2654435761).rotate_left(5) ^ b.wrapping_mul(40503)) & 4095
    };
    let limit = input.len() / 10;
    let mut i = 0;
    while i < input.len() {
        if w.out.len() > limit {
            return None;
        }
        let current = value(i);
        let k = key(i);
        let mut prev = one[k] as usize;
        if i + 32 <= input.len() {
            let p = two[double(k, key(i + 16))] as usize;
            if p > 0 && i - p <= 32768 && value(p) == current && value(p + 16) == value(i + 16) {
                prev = p;
            }
        }
        let mut len = 16;
        let mut literals = 0;
        if prev != 0 && i - prev <= 32768 && value(prev) == current {
            // Restrict the match to 16 full pairs, below DEFLATE's 258-byte limit.
            while len < 256 && i + len + 16 <= input.len() && value(i + len) == value(prev + len) {
                len += 16;
            }
        } else {
            // The highest differing bit identifies the entire literal prefix.
            // A shorter suffix than three bytes cannot be represented as a copy.
            let p = column[column_key(i)] as usize;
            prev = if p != 0 && i - p <= 32768 {
                p
            } else {
                i.saturating_sub(16)
            };
            literals = if i == 0 {
                16
            } else {
                (128 - (current ^ value(prev)).leading_zeros()).div_ceil(8) as usize
            };
            if literals > 13 {
                literals = 16
            }
            for &x in &input[i..i + literals] {
                w.push(code.code[usize::from(x)])
            }
        }
        if literals < len {
            table.emit(&mut w, len - literals, i - prev)
        }
        let end = i + len;
        while i < end {
            let k = key(i);
            if i + 32 <= input.len() {
                two[double(k, key(i + 16))] = i as u32
            }
            one[k] = i as u32;
            column[column_key(i)] = i as u32;
            i += 16;
        }
    }
    w.push(code.code[256]);
    w.finish();
    out.extend_from_slice(&libdeflater::adler32(input).to_be_bytes());
    (out.len() <= limit).then_some(out.len())
}
