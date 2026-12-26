//! Read-context key computation from GATK 4.7.0.0 ContextCovariate.
#![allow(non_snake_case)]

use crate::base_utils::{baseIndexToSimpleBase, simpleBaseToBaseIndex};

const LENGTH_BITS: u32 = 4;
const LENGTH_MASK: i32 = 15;
const MAX_DNA_CONTEXT: u8 = 13;
pub const UNKNOWN_OR_ERROR_CONTEXT_CODE: i32 = -1;

/// Represents a context size already validated by the upstream constructor.
#[derive(Clone, Copy)]
pub struct ContextSize(u8);

impl ContextSize {
    pub fn new(size: i32) -> Option<Self> {
        (1..=i32::from(MAX_DNA_CONTEXT))
            .contains(&size)
            .then_some(Self(size as u8))
    }
}

pub fn createMask(contextSize: ContextSize) -> i32 {
    let mut mask = 0;
    for _ in 0..contextSize.0 {
        mask = (mask << 2) | 3;
    }
    mask << LENGTH_BITS
}

/// The private byte-array overload. Its two production callers supply valid Java ranges.
pub fn keyFromContext(dna: &[u8]) -> i32 {
    let mut key = dna.len() as i32;
    let mut bitOffset = LENGTH_BITS;
    for &base in dna {
        let index = simpleBaseToBaseIndex(base);
        if index == -1 {
            return UNKNOWN_OR_ERROR_CONTEXT_CODE;
        }
        key |= index.wrapping_shl(bitOffset);
        bitOffset = bitOffset.wrapping_add(2);
    }
    key
}

pub fn getReadContextAtEachPosition(bases: &[u8], contextSize: ContextSize, mask: i32) -> Vec<i32> {
    let size = usize::from(contextSize.0);
    let mut keys = Vec::with_capacity(bases.len());
    keys.resize((size - 1).min(bases.len()), UNKNOWN_OR_ERROR_CONTEXT_CODE);
    if bases.len() < size {
        return keys;
    }
    let newBaseOffset = 2 * (size - 1) + LENGTH_BITS as usize;
    let mut currentKey = keyFromContext(&bases[..size]);
    keys.push(currentKey);

    let mut currentNPenalty = 0;
    if currentKey == UNKNOWN_OR_ERROR_CONTEXT_CODE {
        currentKey = 0;
        currentNPenalty = size - 1;
        let mut offset = newBaseOffset;
        loop {
            let baseIndex = simpleBaseToBaseIndex(bases[currentNPenalty]);
            if baseIndex == -1 {
                break;
            }
            currentKey |= baseIndex << offset;
            offset -= 2;
            currentNPenalty -= 1;
        }
    }

    for &base in &bases[size..] {
        let baseIndex = simpleBaseToBaseIndex(base);
        if baseIndex == -1 {
            currentNPenalty = size;
            currentKey = 0;
        } else {
            currentKey = ((currentKey >> 2) & mask)
                | (baseIndex << newBaseOffset)
                | i32::from(contextSize.0);
        }
        if currentNPenalty == 0 {
            keys.push(currentKey);
        } else {
            currentNPenalty -= 1;
            keys.push(UNKNOWN_OR_ERROR_CONTEXT_CODE);
        }
    }
    keys
}

pub fn contextFromKey(key: i32) -> Result<String, &'static str> {
    if key < 0 {
        return Err("dna conversion cannot handle negative numbers. Possible overflow?");
    }
    let length = key & LENGTH_MASK;
    let mut mask = 48i32;
    let mut offset = LENGTH_BITS;
    let mut dna = String::with_capacity(length as usize);
    for _ in 0..length {
        let baseIndex = (key & mask).wrapping_shr(offset);
        dna.push(char::from(baseIndexToSimpleBase(baseIndex)));
        mask <<= 2;
        offset += 2;
    }
    Ok(dna)
}

pub fn maximumKeyValue(mismatchesContextSize: ContextSize, indelsContextSize: ContextSize) -> i32 {
    let length = mismatchesContextSize.0.max(indelsContextSize.0);
    i32::from(length) | createMask(ContextSize(length))
}

pub fn getStrandedOffset(isNegativeStrand: bool, offset: i32, readLength: i32) -> i32 {
    if isNegativeStrand {
        readLength.wrapping_sub(offset).wrapping_sub(1)
    } else {
        offset
    }
}

/// Context configuration after the GATK constructor has validated its two sizes.
pub struct ContextCovariate {
    mismatchesContextSize: ContextSize,
    indelsContextSize: ContextSize,
    mismatchesKeyMask: i32,
    indelsKeyMask: i32,
}

impl ContextCovariate {
    pub fn new(mismatchesContextSize: ContextSize, indelsContextSize: ContextSize) -> Self {
        Self {
            mismatchesContextSize,
            indelsContextSize,
            mismatchesKeyMask: createMask(mismatchesContextSize),
            indelsKeyMask: createMask(indelsContextSize),
        }
    }

    /// The caller obtains strandedClippedBases using getStrandedClippedBytes.
    /// addCovariate writes into the current column of PerReadCovariateMatrix.
    pub fn recordValues<E>(
        &self,
        originalReadLength: i32,
        strandedClippedBases: &[u8],
        negativeStrand: bool,
        recordIndelValues: bool,
        addCovariate: impl FnMut(i32, i32, i32, i32) -> Result<(), E>,
    ) -> Result<(), E> {
        self.record_values_with_strand(
            originalReadLength,
            strandedClippedBases,
            || Ok(negativeStrand),
            recordIndelValues,
            addCovariate,
        )
    }
    pub fn record_values_with_strand<E>(
        &self,
        originalReadLength: i32,
        strandedClippedBases: &[u8],
        negative_strand: impl FnOnce() -> Result<bool, E>,
        recordIndelValues: bool,
        mut addCovariate: impl FnMut(i32, i32, i32, i32) -> Result<(), E>,
    ) -> Result<(), E> {
        let mismatches = getReadContextAtEachPosition(
            strandedClippedBases,
            self.mismatchesContextSize,
            self.mismatchesKeyMask,
        );
        let readLengthAfterClipping = strandedClippedBases.len() as i32;
        if readLengthAfterClipping != originalReadLength {
            for i in 0..originalReadLength {
                addCovariate(0, 0, 0, i)?;
            }
        }
        let negativeStrand = negative_strand()?;
        if recordIndelValues {
            let indels = getReadContextAtEachPosition(
                strandedClippedBases,
                self.indelsContextSize,
                self.indelsKeyMask,
            );
            for (i, (mismatch, indel)) in mismatches.into_iter().zip(indels).enumerate() {
                let readOffset =
                    getStrandedOffset(negativeStrand, i as i32, readLengthAfterClipping);
                addCovariate(mismatch, indel, indel, readOffset)?;
            }
        } else {
            for (i, mismatch) in mismatches.into_iter().enumerate() {
                let readOffset =
                    getStrandedOffset(negativeStrand, i as i32, readLengthAfterClipping);
                addCovariate(mismatch, 0, 0, readOffset)?;
            }
        }
        Ok(())
    }
}

impl<T> crate::covariate::Covariate<T> for ContextCovariate {
    const CLASS_NAME: &'static str = stringify!(ContextCovariate);
    type Value = [u8];
    type Key = i32;
    type Formatted<'a> = Result<Option<String>, &'static str> where Self: 'a;

    fn recordValues<R: crate::standard_covariate_list::StandardRead<T>>(
        &self,
        read: &mut R,
        recordIndelValues: bool,
        add: impl FnMut(i32, i32, i32, i32) -> Result<(), R::Error>,
    ) -> Result<(), R::Error> {
        let input = read.context_inputs()?;
        self.record_values_with_strand(
            input.original_length,
            input.stranded_clipped_bases.as_ref(),
            || read.context_reverse(),
            recordIndelValues,
            add,
        )
    }

    fn formatKey(&self, key: i32) -> Self::Formatted<'_> {
        (key != -1).then(|| contextFromKey(key)).transpose()
    }
    fn keyFromValue(&self, value: &Self::Value) -> Self::Key {
        keyFromContext(value)
    }
    fn maximumKeyValue(&self) -> i32 {
        maximumKeyValue(self.mismatchesContextSize, self.indelsContextSize)
    }
}
