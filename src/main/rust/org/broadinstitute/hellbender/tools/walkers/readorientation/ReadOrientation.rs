#![allow(non_snake_case)]
#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub enum ReadOrientation {
    F1R2,
    F2R1,
}
impl ReadOrientation {
    pub const SIZE: usize = 2;
    pub const fn values() -> [Self; Self::SIZE] {
        [Self::F1R2, Self::F2R1]
    }
    pub fn getOtherOrientation(self) -> Self {
        match self {
            Self::F1R2 => Self::F2R1,
            Self::F2R1 => Self::F1R2,
        }
    }
}
