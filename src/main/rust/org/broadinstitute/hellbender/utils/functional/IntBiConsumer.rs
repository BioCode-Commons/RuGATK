//! Primitive two-integer callback. GenotypeAlleleCounts stores nonnegative
//! Java indices and copy counts as u32, so no widening or boxing is needed.
#![allow(non_snake_case)]

pub trait IntBiConsumer<I = i32>: FnMut(I, I) {
    #[inline]
    fn accept(&mut self, alleleIndex: I, alleleCount: I) {
        self(alleleIndex, alleleCount)
    }
}

impl<I, F: FnMut(I, I)> IntBiConsumer<I> for F {}
