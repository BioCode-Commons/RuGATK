//! Full posterior summary columns. ParameterDecileCollection has a separate
//! ten-column schema with only the parameter name and the nine deciles.
#![allow(non_camel_case_types)]

use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[repr(usize)]
pub enum ParameterTableColumn {
    PARAMETER_NAME,
    POSTERIOR_MODE,
    POSTERIOR_LOWER,
    POSTERIOR_UPPER,
    POSTERIOR_10,
    POSTERIOR_20,
    POSTERIOR_30,
    POSTERIOR_40,
    POSTERIOR_50,
    POSTERIOR_60,
    POSTERIOR_70,
    POSTERIOR_80,
    POSTERIOR_90,
}

impl ParameterTableColumn {
    pub const COLUMNS: [&'static str; 13] = [
        "PARAMETER_NAME",
        "POSTERIOR_MODE",
        "POSTERIOR_LOWER",
        "POSTERIOR_UPPER",
        "POSTERIOR_10",
        "POSTERIOR_20",
        "POSTERIOR_30",
        "POSTERIOR_40",
        "POSTERIOR_50",
        "POSTERIOR_60",
        "POSTERIOR_70",
        "POSTERIOR_80",
        "POSTERIOR_90",
    ];

    pub const fn values() -> [Self; 13] {
        [
            Self::PARAMETER_NAME,
            Self::POSTERIOR_MODE,
            Self::POSTERIOR_LOWER,
            Self::POSTERIOR_UPPER,
            Self::POSTERIOR_10,
            Self::POSTERIOR_20,
            Self::POSTERIOR_30,
            Self::POSTERIOR_40,
            Self::POSTERIOR_50,
            Self::POSTERIOR_60,
            Self::POSTERIOR_70,
            Self::POSTERIOR_80,
            Self::POSTERIOR_90,
        ]
    }

    pub const fn ordinal(self) -> usize {
        self as usize
    }

    pub const fn name(self) -> &'static str {
        Self::COLUMNS[self.ordinal()]
    }
}

impl fmt::Display for ParameterTableColumn {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.name())
    }
}
