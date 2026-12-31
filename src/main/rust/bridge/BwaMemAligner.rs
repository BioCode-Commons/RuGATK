//! Plain C ABI for the pinned BWA implementation and 1.0.4 alignment codec.
//! BWA itself and all scoring defaults come from the pinned native library.
#![allow(non_snake_case)]

use super::{BwaMemIndex, INDEX_LOCK};
use crate::{
    bwa_mem_alignment::BwaMemAlignment,
    failure::{Failure, HtsResult},
    queryname_sam::exception,
};
use std::{
    ffi::{c_char, c_void},
    fmt::Write,
    ptr::NonNull,
};

type Init = unsafe extern "C" fn() -> *mut c_void;
type Align = unsafe extern "C" fn(*mut c_void, *mut c_void, *mut c_char, *mut usize) -> *mut c_void;

struct Allocation(NonNull<u8>);
impl Drop for Allocation {
    fn drop(&mut self) {
        unsafe extern "C" {
            fn free(p: *mut c_void);
        }
        // SAFETY: both mem_opt_init and jnibwa_createAlignments return
        // malloc-family allocations for which this object is the sole owner.
        unsafe { free(self.0.as_ptr().cast()) }
    }
}

fn malformed() -> Failure {
    Failure(
        69,
        "Unexpected gatk-bwamem-jni 1.0.4 alignment buffer".into(),
    )
}

/// Own the text referenced by an alignment independently of the native buffer.
pub struct Alignment {
    core: BwaMemAlignment<'static>,
    cigar: String,
    mdTag: Option<String>,
    xaTag: Option<String>,
}
impl Alignment {
    pub fn asAlignment(&self) -> BwaMemAlignment<'_> {
        BwaMemAlignment {
            cigar: Some(&self.cigar),
            mdTag: self.mdTag.as_deref(),
            xaTag: self.xaTag.as_deref(),
            ..self.core
        }
    }
}

struct Output {
    data: Allocation,
    size: usize,
    position: usize,
}
impl Output {
    fn skip(&mut self, n: usize) -> HtsResult<usize> {
        let start = self.position;
        let end = start
            .checked_add(n)
            .filter(|&i| i <= self.size)
            .ok_or_else(malformed)?;
        self.position = end;
        Ok(start)
    }
    // Only call at an integer or string, never at uninitialized tag padding.
    fn take(&mut self, n: usize) -> HtsResult<&[u8]> {
        let start = self.skip(n)?;
        // SAFETY: the pinned codec writes exactly these integer/string bytes.
        // skip bounded them to the live allocation. getTag advances past
        // alignment padding without creating Rust references to that padding.
        Ok(unsafe { std::slice::from_raw_parts(self.data.0.as_ptr().add(start), n) })
    }
    fn integer(&mut self) -> HtsResult<i32> {
        Ok(i32::from_ne_bytes(
            self.take(4)?.try_into().map_err(|_| malformed())?,
        ))
    }
    fn count(&mut self) -> HtsResult<usize> {
        usize::try_from(self.integer()?).map_err(|_| malformed())
    }
    fn getTag(&mut self) -> HtsResult<Option<String>> {
        let length = self.count()?;
        if length == 0 {
            return Ok(None);
        }
        let tag = String::from_utf8_lossy(self.take(length)?).into_owned();
        self.skip((4 - (length & 3)) & 3)?;
        Ok(Some(tag))
    }
    fn alignment(&mut self) -> HtsResult<Alignment> {
        let word = self.integer()? as u32;
        let samFlag = (word >> 16) as i32;
        let mut core = BwaMemAlignment {
            samFlag,
            mapQual: (word & 0xff) as i32,
            refId: -1,
            refStart: -1,
            refEnd: -1,
            seqStart: -1,
            seqEnd: -1,
            nMismatches: 0,
            alignerScore: 0,
            suboptimalScore: 0,
            cigar: None,
            mdTag: None,
            xaTag: None,
            mateRefId: -1,
            mateRefStart: -1,
            templateLen: 0,
        };
        let (mut cigar, mut mdTag, mut xaTag) = (String::new(), None, None);
        if samFlag & 4 == 0 {
            core.refId = self.integer()?;
            core.refStart = self.integer()?;
            core.nMismatches = self.integer()?;
            core.alignerScore = self.integer()?;
            core.suboptimalScore = self.integer()?;
            let n = self.count()?;
            let (mut refLen, mut seqLen) = (0i32, 0i32);
            core.seqStart = 0;
            for i in 0..n {
                let x = self.integer()? as u32;
                let length = (x >> 4) as i32;
                let op = b"MID?S???????????"[(x & 15) as usize] as char;
                write!(cigar, "{length}{op}").expect("String");
                if i == 0 && op == 'S' {
                    core.seqStart = length
                }
                if matches!(op, 'M' | 'D') {
                    refLen = refLen.wrapping_add(length)
                }
                if matches!(op, 'M' | 'I') {
                    seqLen = seqLen.wrapping_add(length)
                }
            }
            core.refEnd = core.refStart.wrapping_add(refLen);
            core.seqEnd = core.seqStart.wrapping_add(seqLen);
            mdTag = self.getTag()?;
            xaTag = self.getTag()?;
        }
        if samFlag & 9 == 1 {
            core.mateRefId = self.integer()?;
            core.mateRefStart = self.integer()?;
            core.templateLen = self.integer()?;
        }
        Ok(Alignment {
            core,
            cigar,
            mdTag,
            xaTag,
        })
    }
    fn decode(mut self, n: usize) -> HtsResult<Vec<Vec<Alignment>>> {
        let mut all = Vec::with_capacity(n);
        for _ in 0..n {
            let count = self.count()?;
            if count > (self.size - self.position) / 4 {
                return Err(malformed());
            }
            let mut alignments = Vec::with_capacity(count);
            for _ in 0..count {
                alignments.push(self.alignment()?)
            }
            all.push(alignments)
        }
        if self.position != self.size {
            return Err(malformed());
        }
        Ok(all)
    }
}

// Spark shares a cached index, whereas SingleSequenceReferenceAligner owns a
// private one for exactly the lifetime of the aligner. Never self-borrow.
enum Index<'a> {
    Borrowed(&'a BwaMemIndex),
    Owned(Box<BwaMemIndex>),
}

impl std::ops::Deref for Index<'_> {
    type Target = BwaMemIndex;

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Borrowed(i) => i,
            Self::Owned(i) => i,
        }
    }
}

pub struct BwaMemAligner<'a> {
    index: Index<'a>,
    flags: i32,
    nThreads: Option<i32>,
    replaceFlags: bool,
    minSeedLength: Option<i32>,
    splitFactor: Option<f32>,
    dropRatio: Option<f32>,
    intraCtg: bool,
    zDrop: Option<i32>,
    closed: bool,
}
impl BwaMemAligner<'static> {
    pub(crate) fn withOwnedIndex(index: BwaMemIndex) -> HtsResult<Self> {
        Self::fromIndex(Index::Owned(Box::new(index)))
    }

    pub(crate) fn closeOwnedIndex(&self) -> HtsResult<()> {
        match &self.index {
            Index::Owned(index) => index.close(),
            Index::Borrowed(_) => Ok(()),
        }
    }
}
impl<'a> BwaMemAligner<'a> {
    pub fn new(index: &'a BwaMemIndex) -> HtsResult<Self> {
        Self::fromIndex(Index::Borrowed(index))
    }

    fn fromIndex(index: Index<'a>) -> HtsResult<Self> {
        if !index.isOpen() {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Can't create aligner: bwa-mem index has been closed",
            ));
        }
        Ok(Self {
            index,
            flags: 0,
            nThreads: None,
            replaceFlags: false,
            minSeedLength: None,
            splitFactor: None,
            dropRatio: None,
            intraCtg: false,
            zDrop: None,
            closed: false,
        })
    }

    pub(crate) fn setNThreadsOption(&mut self, threads: usize) {
        self.nThreads = Some(threads.clamp(1, i32::MAX as usize) as i32);
    }

    pub fn close(&mut self) {
        // Only the wrapper owns the index. Closing the aligner releases its
        // options, which the native bridge allocates per call.
        self.closed = true;
    }
    pub fn alignPairs(&mut self) {
        self.flags |= 2
    }
    pub fn reportAllAlignments(&mut self) {
        self.flags |= 8
    }

    fn ensureOpen(&self) -> HtsResult<()> {
        if self.closed {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: The aligner has been closed.".into(),
            ));
        }
        Ok(())
    }

    pub(crate) const MEM_F_ALL: i32 = 0x8;

    pub(crate) fn setFlagOption(&mut self, flag: i32) -> HtsResult<()> {
        self.ensureOpen()?;
        self.replaceFlags = true;
        self.flags = flag;
        Ok(())
    }

    pub(crate) fn setMinSeedLengthOption(&mut self, length: i32) -> HtsResult<()> {
        self.ensureOpen()?;
        self.minSeedLength = Some(length);
        Ok(())
    }

    pub(crate) fn setSplitFactorOption(&mut self, factor: f32) -> HtsResult<()> {
        self.ensureOpen()?;
        self.splitFactor = Some(factor);
        Ok(())
    }

    pub(crate) fn setDropRatioOption(&mut self, ratio: f32) -> HtsResult<()> {
        self.ensureOpen()?;
        self.dropRatio = Some(ratio);
        Ok(())
    }

    pub(crate) fn setIntraCtgOptions(&mut self) -> HtsResult<()> {
        self.ensureOpen()?;
        self.intraCtg = true;
        Ok(())
    }
    pub(crate) fn setZDropOption(&mut self, z: i32) -> HtsResult<()> {
        self.ensureOpen()?;
        self.zDrop = Some(z);
        Ok(())
    }

    pub fn alignSeqs(&self, sequences: &[&[u8]]) -> HtsResult<Vec<Vec<Alignment>>> {
        // Java obtains getOpts() before checking the index or iterating input.
        self.ensureOpen()?;
        if sequences.is_empty() {
            return Ok(Vec::new());
        }
        if self.flags & 2 != 0 && sequences.len() % 2 != 0 {
            return Err(Failure(
                69,
                "Paired alignment requires complete read pairs".into(),
            ));
        }
        let mut capacity = 4usize;
        for &s in sequences {
            // The pinned BWA codec represents an empty read by its terminating
            // NUL alone. Pass it through the real backend, which emits the
            // unmapped alignment and preserves its position in mixed batches.
            if !s.is_ascii() || s.contains(&0) {
                return Err(Failure(
                    69,
                    "BWA expects ASCII sequences without embedded NUL bytes".into(),
                ));
            }
            capacity = capacity
                .checked_add(s.len())
                .and_then(|n| n.checked_add(1))
                .filter(|&n| n <= i32::MAX as usize)
                .ok_or_else(|| {
                    Failure(
                        69,
                        "BWA sequence buffer exceeds Java ByteBuffer capacity".into(),
                    )
                })?;
        }
        // jnibwa_createAlignments reads *(uint32_t *)pSeq before scanning
        // the byte strings. A Vec<u8> allocator only owes byte alignment.
        // Reserve enough room to align the count without a second copy;
        // capacity was bounded to i32::MAX on this 64-bit target above.
        let alignment = std::mem::align_of::<u32>();
        let mut input: Vec<u8> = Vec::with_capacity(capacity + alignment - 1);
        let start = input.as_ptr().align_offset(alignment);
        if start >= alignment {
            return Err(malformed());
        }
        input.resize(start, 0);
        input.extend_from_slice(&(sequences.len() as u32).to_ne_bytes());
        for &s in sequences {
            input.extend_from_slice(s);
            input.push(0);
        }
        let result = {
            // The lease prevents unmapping or dlclose from another thread.
            // Serialize calls that touch BWA formatter and verbosity globals.
            let lease = self.index.refIndex()?;
            let _lock = INDEX_LOCK
                .lock()
                .map_err(|_| Failure(69, "BWA index lock unavailable".into()))?;
            let (init, align): (Init, Align) = {
                let state = self.index.lock();
                let lib = &state.index.as_ref().ok_or_else(malformed)?._library;
                // SAFETY: Library::open pins SHA and ABI. jnibwa.h names
                // a bwaidx_t*, a mem_opt_t*, a mutable char*, and size_t*.
                unsafe {
                    (
                        std::mem::transmute(lib.symbol(c"rugatk_bwa_options_init")?),
                        std::mem::transmute(lib.symbol(c"rugatk_bwa_align")?),
                    )
                }
            };
            // SAFETY: mem_opt_init takes no parameters and allocates one
            // initialized mem_opt_t, released by Allocation even on failure.
            let opts = Allocation(NonNull::new(unsafe { init() }.cast()).ok_or_else(malformed)?);
            let mut size = 0;
            // SAFETY: cb950614, Linux x86-64, sizeof(mem_opt_t)=168,
            // gatk-bwamem-jni 1.0.4 BwaMemAligner.java lines 75-98 uses
            // native-order int at 60/64/92 and float at 76/104. The allocation
            // is malloc-aligned. Unspecified parameters keep the values
            // initialized by mem_opt_init. The native call borrows
            // exactly the count-prefixed, NUL-terminated sequences above.
            let p = unsafe {
                let options = opts.0.as_ptr();
                // Pinned mem_opt_t fields b, o_del, o_ins, pen_clip5 and pen_clip3.
                if self.intraCtg {
                    for (offset, value) in [(4, 9), (8, 16), (16, 16), (28, 5), (32, 5)] {
                        options.add(offset).cast::<i32>().write(value);
                    }
                }
                if let Some(z) = self.zDrop {
                    options.add(40).cast::<i32>().write(z);
                }
                let flags = options.add(60).cast::<i32>();
                if self.replaceFlags {
                    *flags = self.flags;
                } else {
                    *flags |= self.flags;
                }
                if let Some(length) = self.minSeedLength {
                    options.add(64).cast::<i32>().write(length);
                }
                if let Some(factor) = self.splitFactor {
                    options.add(76).cast::<f32>().write(factor);
                }
                if let Some(threads) = self.nThreads {
                    options.add(92).cast::<i32>().write(threads);
                }
                if let Some(ratio) = self.dropRatio {
                    options.add(104).cast::<f32>().write(ratio);
                }
                align(
                    lease.as_ptr(),
                    opts.0.as_ptr().cast(),
                    input[start..].as_mut_ptr().cast(),
                    &mut size,
                )
            };
            let data = Allocation(NonNull::new(p.cast()).ok_or_else(malformed)?);
            if size > i32::MAX as usize {
                return Err(malformed());
            }
            Output {
                data,
                size,
                position: 0,
            }
        };
        result.decode(sequences.len())
    }
}
