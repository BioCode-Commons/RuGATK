//! Serialization overrides for fields supplied by an annotation source.
//! Defaults and overrides for other names are rendered as manual annotations.
use super::engine::GENCODE_FIELDS;
use std::collections::BTreeMap;

pub(in crate::funcotate_segments) struct DataSourceFuncotationFactory {
    overrides: [Option<String>; GENCODE_FIELDS.len()],
    has_overrides: bool,
}

impl DataSourceFuncotationFactory {
    pub(in crate::funcotate_segments) fn initializeAnnotationOverrides(
        prefix: &str,
        annotations: &BTreeMap<String, String>,
    ) -> Self {
        let overrides: [Option<String>; GENCODE_FIELDS.len()] = std::array::from_fn(|i| {
            annotations
                .get(&format!("{prefix}{}", GENCODE_FIELDS[i]))
                .cloned()
        });
        Self {
            has_overrides: overrides.iter().any(Option::is_some),
            overrides,
        }
    }

    /// An incompatible feature list returns the default IGR annotation
    /// before setOverrideValuesInFuncotations is applied.
    pub(in crate::funcotate_segments) fn isFeatureListCompatible(
        &self,
        spans: &[(i32, i32)],
        interval: (i32, i32),
    ) -> bool {
        spans
            .iter()
            .any(|&(begin, end)| begin <= interval.1 && end >= interval.0)
    }

    pub(in crate::funcotate_segments) fn has_overrides(&self) -> bool {
        self.has_overrides
    }

    pub(in crate::funcotate_segments) fn setOverrideValuesInFuncotations<'a>(
        &'a self,
        values: &mut [&'a str; GENCODE_FIELDS.len()],
    ) {
        for (field, replacement) in values.iter_mut().zip(&self.overrides) {
            if let Some(v) = replacement {
                *field = v;
            }
        }
    }
}

use super::{cosmic, locatable, table::Format, vcf_source, xsv, HtsResult, VC};
use std::collections::HashSet;

pub(in crate::funcotate_segments) enum Source {
    Cosmic(cosmic::Config),
    Xsv(xsv::Config),
    Locatable(locatable::Config),
    Vcf(vcf_source::Config),
}

pub(in crate::funcotate_segments) enum Factory {
    Cosmic(Box<cosmic::CosmicFuncotationFactory>),
    Xsv(xsv::SimpleKeyXsvFuncotationFactory),
    Locatable(Box<locatable::LocatableXsvFuncotationFactory>),
    Vcf(Box<vcf_source::VcfFuncotationFactory>),
}
impl Factory {
    pub(in crate::funcotate_segments) fn new(
        source: Source,
        overrides: &BTreeMap<String, String>,
        exclude: &HashSet<&str>,
        format: Format,
    ) -> HtsResult<Self> {
        Ok(match source {
            Source::Cosmic(config) => Self::Cosmic(Box::new(
                cosmic::CosmicFuncotationFactory::new(config, overrides, exclude, format)?,
            )),
            Source::Locatable(config) => Self::Locatable(Box::new(
                locatable::LocatableXsvFuncotationFactory::new(config, overrides, exclude, format)?,
            )),
            Source::Xsv(config) => Self::Xsv(xsv::SimpleKeyXsvFuncotationFactory::new(
                config, overrides, exclude, format,
            )?),
            Source::Vcf(config) => Self::Vcf(Box::new(vcf_source::VcfFuncotationFactory::new(
                config, overrides, exclude, format,
            )?)),
        })
    }
    pub(in crate::funcotate_segments) fn getInfoString(&self) -> &str {
        match self {
            Self::Cosmic(f) => f.getInfoString(),
            Self::Xsv(f) => f.getInfoString(),
            Self::Locatable(f) => f.getInfoString(),
            Self::Vcf(f) => f.getInfoString(),
        }
    }
    pub(in crate::funcotate_segments) fn getSupportedFuncotationFields(&self) -> &[String] {
        match self {
            Self::Cosmic(f) => f.getSupportedFuncotationFields(),
            Self::Xsv(f) => f.getSupportedFuncotationFields(),
            Self::Locatable(f) => f.getSupportedFuncotationFields(),
            Self::Vcf(f) => f.getSupportedFuncotationFields(),
        }
    }
    pub(in crate::funcotate_segments) fn prepare(
        &mut self,
        variant: &VC,
        lookahead: i32,
    ) -> HtsResult<()> {
        match self {
            Self::Cosmic(f) => {
                f.beginVariant();
                Ok(())
            }
            Self::Locatable(f) => f.createFuncotationsOnVariant(variant, lookahead),
            Self::Vcf(f) => f.createFuncotationsOnVariant(variant, lookahead),
            Self::Xsv(_) => Ok(()),
        }
    }
    pub(in crate::funcotate_segments) fn render(&self, transcript: &str, gene: &str, alt: usize) -> &str {
        match self {
            Self::Cosmic(f) => f.annotation(transcript).render(),
            Self::Xsv(f) => f.createFuncotationsOnVariant(gene).render(),
            Self::Vcf(f) => f.annotation(alt).render(),
            Self::Locatable(f) => f.annotation().render(),
        }
    }
    pub(in crate::funcotate_segments) fn close(&mut self) -> HtsResult<()> {
        if let Self::Vcf(f) = self {
            f.close()?;
        }
        Ok(())
    }
}
