//! GATK's legacy key-value pair. Option represents Java null, independently
//! on each side, and accessors borrow the original values.
//! Use JavaLong, JavaFloat and JavaDouble for the corresponding Java boxed
//! numbers. The native values remain available without an allocation.
#![allow(non_snake_case)]

use rupicard_jdk::java::lang::{
    double,
    object::{JavaEq, JavaHash},
};
use std::fmt;

#[derive(Debug)]
pub struct KV<K, V> {
    key: Option<K>,
    value: Option<V>,
}

impl<K, V> KV<K, V> {
    pub fn of(key: Option<K>, value: Option<V>) -> Self {
        Self { key, value }
    }

    pub fn getKey(&self) -> Option<&K> {
        self.key.as_ref()
    }

    pub fn getValue(&self) -> Option<&V> {
        self.value.as_ref()
    }
}

impl<K: JavaEq, V: JavaEq> KV<K, V> {
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other.is_some_and(|other| {
            std::ptr::eq(self, other)
                || (self.key.java_equals(&other.key) && self.value.java_equals(&other.value))
        })
    }
}

impl<K: JavaEq, V: JavaEq> JavaEq for KV<K, V> {
    fn java_equals(&self, other: &Self) -> bool {
        self.equals(Some(other))
    }
}

impl<K: JavaHash, V: JavaHash> KV<K, V> {
    pub fn hashCode(&self) -> i32 {
        // Objects.hash(key, value) starts its two-element array hash at 1.
        31i32.wrapping_add(self.key.java_hash())
            .wrapping_mul(31)
            .wrapping_add(self.value.java_hash())
    }
}

impl<K: JavaHash, V: JavaHash> JavaHash for KV<K, V> {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

impl<K: fmt::Display, V: fmt::Display> fmt::Display for KV<K, V> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fn part<T: fmt::Display>(f: &mut fmt::Formatter<'_>, value: Option<&T>) -> fmt::Result {
            match value {
                Some(v) => fmt::Display::fmt(v, f),
                None => f.write_str("null"),
            }
        }
        f.write_str("(")?;
        part(f, self.getKey())?;
        f.write_str(", ")?;
        part(f, self.getValue())?;
        f.write_str(")")
    }
}

impl<K: fmt::Display, V: fmt::Display> KV<K, V> {
    pub fn toString(&self) -> String {
        self.to_string()
    }
}

/// Java Long as a key or value. Objects.hash uses both halves of the long.
#[repr(transparent)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct JavaLong(pub i64);

impl JavaEq for JavaLong {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

impl JavaHash for JavaLong {
    fn java_hash(&self) -> i32 {
        let bits = self.0 as u64;
        (bits ^ (bits >> 32)) as i32
    }
}

impl fmt::Display for JavaLong {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

/// Float.equals and Float.hashCode both use Float.floatToIntBits. Only
/// the comparison and hash canonicalize NaNs. Signed zeros stay distinct.
#[repr(transparent)]
#[derive(Clone, Copy, Debug)]
pub struct JavaFloat(pub f32);

impl JavaFloat {
    fn floatToIntBits(self) -> u32 {
        if self.0.is_nan() { 0x7fc0_0000 } else { self.0.to_bits() }
    }
}

impl PartialEq for JavaFloat {
    fn eq(&self, other: &Self) -> bool {
        self.floatToIntBits() == other.floatToIntBits()
    }
}
impl Eq for JavaFloat {}

impl JavaEq for JavaFloat {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

impl JavaHash for JavaFloat {
    fn java_hash(&self) -> i32 {
        self.floatToIntBits() as i32
    }
}

impl fmt::Display for JavaFloat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&double::floatToString(self.0))
    }
}

/// Double.equals compares all 64 canonical bits before the hash folds them.
#[repr(transparent)]
#[derive(Clone, Copy, Debug)]
pub struct JavaDouble(pub f64);

impl JavaDouble {
    fn doubleToLongBits(self) -> u64 {
        if self.0.is_nan() { 0x7ff8_0000_0000_0000 } else { self.0.to_bits() }
    }
}

impl PartialEq for JavaDouble {
    fn eq(&self, other: &Self) -> bool {
        self.doubleToLongBits() == other.doubleToLongBits()
    }
}
impl Eq for JavaDouble {}

impl JavaEq for JavaDouble {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

impl JavaHash for JavaDouble {
    fn java_hash(&self) -> i32 {
        JavaLong(self.doubleToLongBits() as i64).java_hash()
    }
}

impl fmt::Display for JavaDouble {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&double::toString(self.0))
    }
}
