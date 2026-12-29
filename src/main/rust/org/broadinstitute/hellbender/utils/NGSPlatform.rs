//! Canonical platform names in the original PL matching order.
#![allow(non_snake_case, non_camel_case_types)]

use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::library::read_group,
    sequencer_flow_class::SequencerFlowClass,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::lang::j_str::JStr;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NGSPlatform {
    ILLUMINA,
    SOLID,
    LS454,
    COMPLETE_GENOMICS,
    PACBIO,
    ION_TORRENT,
    CAPILLARY,
    HELICOS,
    ULTIMA,
    UNKNOWN,
}

impl NGSPlatform {
    pub const fn values() -> [Self; 10] {
        use NGSPlatform::*;
        [
            ILLUMINA,
            SOLID,
            LS454,
            COMPLETE_GENOMICS,
            PACBIO,
            ION_TORRENT,
            CAPILLARY,
            HELICOS,
            ULTIMA,
            UNKNOWN,
        ]
    }

    // The enum literals are already upper case in every locale.
    fn BAM_PL_NAMES(self) -> &'static [&'static str] {
        match self {
            Self::ILLUMINA => &["ILLUMINA", "SLX", "SOLEXA"],
            Self::SOLID => &["SOLID"],
            Self::LS454 => &["454", "LS454"],
            Self::COMPLETE_GENOMICS => &["COMPLETE"],
            Self::PACBIO => &["PACBIO"],
            Self::ION_TORRENT => &["IONTORRENT"],
            Self::CAPILLARY => &["CAPILLARY"],
            Self::HELICOS => &["HELICOS"],
            Self::ULTIMA => &["ULTIMA"],
            Self::UNKNOWN => &["UNKNOWN"],
        }
    }

    pub fn getDefaultPlatform(self) -> &'static str {
        self.BAM_PL_NAMES()[0]
    }

    pub fn getSequencerType(self) -> SequencerFlowClass {
        match self {
            Self::ILLUMINA | Self::SOLID | Self::COMPLETE_GENOMICS | Self::PACBIO => {
                SequencerFlowClass::DISCRETE
            }
            Self::LS454 | Self::ION_TORRENT | Self::ULTIMA => SequencerFlowClass::FLOW,
            Self::CAPILLARY | Self::HELICOS | Self::UNKNOWN => SequencerFlowClass::OTHER,
        }
    }

    /// Match ReadUtils.getSAMReadGroupRecord against the caller's header.
    /// A missing RG never dereferences the header.
    pub fn fromRead(read: Option<&SAMRecord>, header: Option<&SAMFileHeader>) -> HtsResult<Self> {
        let read = read.ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: read cannot be null".into())
        })?;
        let Some(id) = read_group(read)? else {
            return Ok(Self::UNKNOWN);
        };
        let header = header.ok_or_else(|| Failure(
            3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getReadGroup(String)\" because \"header\" is null".into()
        ))?;
        let platform = header.getReadGroup(id).and_then(|group| group.getPlatform());
        Ok(Self::fromReadGroupPL(platform))
    }

    pub fn fromReadGroupPL(plFromRG: Option<&str>) -> Self {
        let Some(pl) = plFromRG else {
            return Self::UNKNOWN;
        };
        // GATK forces Locale.US at startup. Canonical ASCII tags need no copy.
        let upper = (!pl.is_ascii() || pl.bytes().any(|b| b.is_ascii_lowercase()))
            .then(|| JStr::from(pl).toUpperCase_en_US());
        for platform in Self::values() {
            for &name in platform.BAM_PL_NAMES() {
                // The aliases are all ASCII. Compare directly with UTF-16
                // units to avoid constructing a temporary string per alias.
                let matched = match &upper {
                    None => pl.contains(name),
                    Some(s) => s.as_units().windows(name.len())
                        .any(|part| part.iter().copied().eq(name.encode_utf16())),
                };
                if matched {
                    return platform;
                }
            }
        }
        Self::UNKNOWN
    }

    pub fn isKnown(platform: Option<&str>) -> bool {
        Self::fromReadGroupPL(platform) != Self::UNKNOWN
    }

    pub fn knownPlatformsString() -> String {
        let mut names = String::new();
        for platform in Self::values() {
            for name in platform.BAM_PL_NAMES() {
                if !names.is_empty() {
                    names.push(',');
                }
                names.push_str(name);
            }
        }
        names
    }
}
