//! Ordered keys for the nine posterior deciles.
#![allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[repr(usize)]
pub enum Decile {
    DECILE_10,
    DECILE_20,
    DECILE_30,
    DECILE_40,
    DECILE_50,
    DECILE_60,
    DECILE_70,
    DECILE_80,
    DECILE_90,
}

impl Decile {
    pub const fn values() -> [Self; 9] {
        [
            Self::DECILE_10,
            Self::DECILE_20,
            Self::DECILE_30,
            Self::DECILE_40,
            Self::DECILE_50,
            Self::DECILE_60,
            Self::DECILE_70,
            Self::DECILE_80,
            Self::DECILE_90,
        ]
    }
}
