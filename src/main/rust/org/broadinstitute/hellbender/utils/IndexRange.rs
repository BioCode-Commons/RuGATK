//! Mutable half-open signed index range from GATK 4.7.0.0.
#![allow(non_snake_case)]

use std::{any::Any, cell::Cell};

/// The callback's Err represents a Java exception and ends traversal immediately.
pub type IndexFunction<'a, T> = dyn FnMut(i32) -> Result<T, String> + 'a;

#[derive(Debug, PartialEq, Eq)]
pub struct IndexRange {
    from: Cell<i32>,
    to: Cell<i32>,
}

fn required<T: ?Sized>(callback: Option<&mut T>) -> Result<&mut T, String> {
    callback.ok_or_else(|| {
        "java.lang.IllegalArgumentException: the lambda function cannot be null".into()
    })
}

impl IndexRange {
    pub fn new(from_index: i32, to_index: i32) -> Result<Self, String> {
        let range = Self {
            from: Cell::new(from_index),
            to: Cell::new(to_index),
        };
        range.validate()?;
        Ok(range)
    }

    fn validate(&self) -> Result<(), String> {
        if self.from.get() > self.to.get() {
            return Err(
                "java.lang.IllegalArgumentException: the range size cannot be negative".into(),
            );
        }
        if self.from.get() < 0 {
            return Err(
                "java.lang.IllegalArgumentException: the range cannot contain negative indices"
                    .into(),
            );
        }
        Ok(())
    }

    // GATK mutates before validation. A failed shift leaves the new endpoints visible.
    pub fn shift(&self, shift: i32) -> Result<(), String> {
        self.to.set(self.to.get().wrapping_add(shift));
        self.from.set(self.from.get().wrapping_add(shift));
        self.validate()
    }
    pub fn shiftLeft(&self, shift: i32) -> Result<(), String> {
        self.shift(shift.wrapping_neg())
    }
    pub fn shiftStart(&self, shift: i32) -> Result<(), String> {
        self.from.set(self.from.get().wrapping_add(shift));
        self.validate()
    }
    pub fn shiftStartLeft(&self, shift: i32) -> Result<(), String> {
        self.shiftStart(shift.wrapping_neg())
    }
    pub fn shiftEnd(&self, shift: i32) -> Result<(), String> {
        self.to.set(self.to.get().wrapping_add(shift));
        self.validate()
    }
    pub fn shiftEndLeft(&self, shift: i32) -> Result<(), String> {
        self.shiftEnd(shift.wrapping_neg())
    }
    pub fn getStart(&self) -> i32 {
        self.from.get()
    }
    pub fn getEnd(&self) -> i32 {
        self.to.get()
    }
    pub fn size(&self) -> i32 {
        self.to.get().wrapping_sub(self.from.get())
    }
    pub fn isValidLength(&self, length: i32) -> bool {
        self.to.get() <= length
    }

    // A Java callback can shift this same range. The loop's upper bound stays live.
    fn visit<E>(&self, mut action: impl FnMut(i32) -> Result<(), E>) -> Result<(), E> {
        let mut i = self.from.get();
        while i < self.to.get() {
            action(i)?;
            i += 1;
        }
        Ok(())
    }
    pub fn forEach(&self, lambda: Option<&mut IndexFunction<'_, ()>>) -> Result<(), String> {
        self.visit(required(lambda)?)
    }
    fn map<T: Copy + Default>(
        &self,
        lambda: Option<&mut IndexFunction<'_, T>>,
    ) -> Result<Vec<T>, String> {
        let lambda = required(lambda)?;
        let size = self.size();
        if size < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {size}"));
        }
        let mut result = vec![T::default(); size as usize];
        self.visit::<String>(|i|{
            // The JVM computes the destination index before calling the lambda,
            // then performs the bounds check as part of the array store.
            let offset=i.wrapping_sub(self.from.get());
            let value=lambda(i)?;
            let dest=result.get_mut(offset as usize).ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {size}"))?;
            *dest=value;Ok(())
        })?;
        Ok(result)
    }
    pub fn mapToDouble(
        &self,
        lambda: Option<&mut IndexFunction<'_, f64>>,
    ) -> Result<Vec<f64>, String> {
        self.map(lambda)
    }
    pub fn mapToInteger(
        &self,
        lambda: Option<&mut IndexFunction<'_, i32>>,
    ) -> Result<Vec<i32>, String> {
        self.map(lambda)
    }

    /// Ordered floating-point addition. A mixed-NaN reduction can return different
    /// raw NaN payloads across executions of the original Java code.
    pub fn sum(&self, lambda: Option<&mut IndexFunction<'_, f64>>) -> Result<f64, String> {
        self.try_sum(required(lambda)?)
    }

    // Keep the original exception type when a callback invokes Commons Math
    // in the calling JVM instead of the standalone math worker.
    pub(crate) fn try_sum<E>(
        &self,
        mut lambda: impl FnMut(i32) -> Result<f64, E>,
    ) -> Result<f64, E> {
        let mut sum = 0.0;
        self.visit::<E>(|i| {
            sum += lambda(i)?;
            Ok(())
        })?;
        Ok(sum)
    }
    pub fn sumInt(&self, lambda: Option<&mut IndexFunction<'_, i32>>) -> Result<i32, String> {
        let lambda = required(lambda)?;
        let mut sum = 0_i32;
        self.visit::<String>(|i| {
            sum = sum.wrapping_add(lambda(i)?);
            Ok(())
        })?;
        Ok(sum)
    }
    pub fn filter(
        &self,
        predicate: Option<&mut IndexFunction<'_, bool>>,
    ) -> Result<Vec<i32>, String> {
        let predicate =
            predicate.ok_or("java.lang.IllegalArgumentException: predicate may not be null")?;
        let mut result = Vec::new();
        self.visit::<String>(|i| {
            if predicate(i)? {
                result.push(i);
            }
            Ok(())
        })?;
        Ok(result)
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other.and_then(|v| v.downcast_ref::<Self>()) == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        31_i32
            .wrapping_add(self.from.get())
            .wrapping_mul(31)
            .wrapping_add(self.to.get())
    }
    /// Main.java sets Locale.US before String.format("%d-%d", from, to).
    /// Both endpoints use signed decimal digits without padding or grouping,
    /// including the current values left behind by a failed shift.
    pub fn toString(&self) -> Result<String, String> {
        Ok(format!("{}-{}", self.from.get(), self.to.get()))
    }
}
