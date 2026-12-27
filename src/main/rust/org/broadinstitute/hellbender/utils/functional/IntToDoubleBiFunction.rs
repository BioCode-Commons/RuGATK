//! Two primitive integer inputs and a double result. DRAGstr table accessors
//! propagate lookup failures with HtsResult<f64> rather than throwing.
#![allow(non_snake_case)]

pub trait IntToDoubleBiFunction<I = i32, R = f64>: FnMut(I, I) -> R {
    #[inline]
    fn apply(&mut self, alleleIndex: I, alleleCount: I) -> R {
        self(alleleIndex, alleleCount)
    }
}

impl<I, R, F: FnMut(I, I) -> R> IntToDoubleBiFunction<I, R> for F {}
