//! Resolve the read filters implemented by the Rust ReadWalker.
use super::{
    fragment_length_filter::FragmentLengthReadFilter,
    mapping_quality_filter::MappingQualityReadFilter, read_length_filter::ReadLengthReadFilter,
    source::Header,
};
use crate::{reference_types::HtsResult, sam_record_read::ReadData};

const WELLFORMED: &str = "WellformedReadFilter";
const MAPPING: &str = "MappingQualityReadFilter";
const LENGTH: &str = "ReadLengthReadFilter";
const FRAGMENT: &str = "FragmentLengthReadFilter";

pub(super) enum Filter {
    Wellformed,
    Mapping(MappingQualityReadFilter),
    Length(ReadLengthReadFilter),
    Fragment(FragmentLengthReadFilter),
}

impl Filter {
    pub fn test(&self, read: &mut ReadData, header: &Header) -> HtsResult<bool> {
        Ok(match self {
            Self::Wellformed => return crate::wellformed_read_filter::test(read, header),
            Self::Mapping(f) => f.test(read.getMappingQuality()?),
            Self::Length(f) => f.test(read.getLength()? as i32),
            Self::Fragment(f) => f.test(read.flags() & 1 != 0, read.getFragmentLength()?),
        })
    }
}

#[derive(Default)]
pub(super) struct FilterArguments<'a> {
    enabled: Vec<&'a str>,
    mapping_min: Option<i32>,
    mapping_max: Option<i32>,
    length_min: Option<i32>,
    length_max: Option<i32>,
    fragment_min: Option<i32>,
    fragment_max: Option<i32>,
}

impl<'a> FilterArguments<'a> {
    pub fn enable(&mut self, name: &'a str) -> Result<(), String> {
        if !matches!(name, WELLFORMED | MAPPING | LENGTH | FRAGMENT) {
            return Err(format!("Unsupported read filter: {name}"));
        }
        if self.enabled.contains(&name) {
            return Err(format!("Read filter was enabled more than once: {name}"));
        }
        self.enabled.push(name);
        Ok(())
    }

    pub fn number(&mut self, flag: &str) -> Option<&mut Option<i32>> {
        match flag {
            "--minimum-mapping-quality" => Some(&mut self.mapping_min),
            "--maximum-mapping-quality" => Some(&mut self.mapping_max),
            "--min-read-length" => Some(&mut self.length_min),
            "--max-read-length" => Some(&mut self.length_max),
            "--min-fragment-length" => Some(&mut self.fragment_min),
            "--max-fragment-length" => Some(&mut self.fragment_max),
            _ => None,
        }
    }

    pub fn resolve(
        self,
        disable_all: bool,
        disable_wellformed: bool,
    ) -> Result<Vec<Filter>, String> {
        for (name, supplied) in [
            (
                MAPPING,
                self.mapping_min.is_some() || self.mapping_max.is_some(),
            ),
            (
                LENGTH,
                self.length_min.is_some() || self.length_max.is_some(),
            ),
            (
                FRAGMENT,
                self.fragment_min.is_some() || self.fragment_max.is_some(),
            ),
        ] {
            if supplied && !self.enabled.contains(&name) {
                return Err(format!(
                    "Read filter arguments require --read-filter {name}"
                ));
            }
        }
        let mut result = Vec::new();
        for name in self.enabled {
            result.push(match name {
                WELLFORMED if disable_wellformed => {
                    return Err(format!("{name} is both enabled and disabled"))
                }
                WELLFORMED if !disable_all => continue,
                WELLFORMED => Filter::Wellformed,
                MAPPING => Filter::Mapping(MappingQualityReadFilter {
                    minimum: self.mapping_min.unwrap_or(10),
                    maximum: self.mapping_max,
                }),
                LENGTH => Filter::Length(ReadLengthReadFilter {
                    minimum: self.length_min.unwrap_or(1),
                    maximum: self
                        .length_max
                        .ok_or("Argument max-read-length was missing: Argument 'max-read-length' is required")?,
                }),
                FRAGMENT => Filter::Fragment(FragmentLengthReadFilter {
                    minimum: self.fragment_min.unwrap_or(0),
                    maximum: self.fragment_max.unwrap_or(1_000_000),
                }),
                _ => unreachable!("filter name validated on enable"),
            });
        }
        Ok(result)
    }
}
