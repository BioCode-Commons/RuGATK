//! Rust port of GATK 4.7.0.0 UnsignedTypeUtil.java.
//! Reinterpret each Java primitive's bits as unsigned before widening.
#![allow(non_snake_case)]

pub const fn uByteToInt(unsignedByte: i8) -> i32 {
    unsignedByte as u8 as i32
}

/// Java promotes the masked short expression to int.
pub const fn uByteToShort(unsignedByte: i8) -> i32 {
    unsignedByte as u8 as i32
}

pub const fn uShortToInt(unsignedShort: i16) -> i32 {
    unsignedShort as u16 as i32
}

pub const fn uIntToLong(unsignedInt: i32) -> i64 {
    unsignedInt as u32 as i64
}
