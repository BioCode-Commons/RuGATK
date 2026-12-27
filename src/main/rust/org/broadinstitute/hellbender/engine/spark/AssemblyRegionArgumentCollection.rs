#![allow(non_snake_case)]
#[cfg(feature="htsjdk-jni")]
use crate::reference_types::{Failure,HtsResult};
#[cfg(not(feature="htsjdk-jni"))]
use crate::failure::{Failure,HtsResult};

pub struct AssemblyRegionArgumentCollection {
    pub forceActive: bool,
    pub indelPaddingForGenotyping: i32,
    pub snpPaddingForGenotyping: i32,
    pub strPaddingForGenotyping: i32,
    pub maxExtensionIntoRegionPadding: i32,
    pub enableLegacyAssemblyRegionTrimming: bool,
    pub minAssemblyRegionSize: i32,
    pub maxAssemblyRegionSize: i32,
    pub assemblyRegionPadding: i32,
    pub maxReadsPerAlignmentStart: i32,
    pub activeProbThreshold: f64,
    pub maxProbPropagationDistance: i32,
}
impl Default for AssemblyRegionArgumentCollection {
    fn default() -> Self {
        Self {
            forceActive: false,
            indelPaddingForGenotyping: 75,
            snpPaddingForGenotyping: 20,
            strPaddingForGenotyping: 75,
            maxExtensionIntoRegionPadding: 25,
            enableLegacyAssemblyRegionTrimming: false,
            minAssemblyRegionSize: 50,
            maxAssemblyRegionSize: 300,
            assemblyRegionPadding: 100,
            maxReadsPerAlignmentStart: 50,
            activeProbThreshold: 0.002,
            maxProbPropagationDistance: 50,
        }
    }
}

impl AssemblyRegionArgumentCollection {
    pub fn validate(&self) -> HtsResult<()> {
        let bad = |message: String| {
            Failure(2,format!("org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue: {message}"))
        };
        if self.minAssemblyRegionSize <= 0 || self.maxAssemblyRegionSize <= 0 {
            return Err(bad(
                "Illegal argument value: min/max assembly region size must be > 0".into(),
            ));
        }
        if self.minAssemblyRegionSize > self.maxAssemblyRegionSize {
            return Err(bad(
                "Illegal argument value: minAssemblyRegionSize must be <= maxAssemblyRegionSize"
                    .into(),
            ));
        }
        if self.assemblyRegionPadding < 0 {
            return Err(bad(
                "Illegal argument value: assemblyRegionPadding must be >= 0".into(),
            ));
        }
        if self.maxReadsPerAlignmentStart < 0 {
            return Err(bad(
                "Illegal argument value: maxReadsPerAlignmentStart must be >= 0".into(),
            ));
        }
        if self.snpPaddingForGenotyping < 0 {
            return Err(bad(format!(
                "Argument paddingAroundSNPs has a bad value: {}< 0",
                self.snpPaddingForGenotyping
            )));
        }
        if self.indelPaddingForGenotyping < 0 {
            return Err(bad(format!(
                "Argument paddingAroundIndels has a bad value: {}< 0",
                self.indelPaddingForGenotyping
            )));
        }
        Ok(())
    }
}

#[cfg(all(feature="jdk-math",feature="htsjdk-jni"))]
pub(crate) mod arguments {
    use super::AssemblyRegionArgumentCollection;
    use crate::{
        command_line_program::{Argument, Cardinality::{Bool, Optional}},
        haplotype_caller_argument_collection::Value,
        reference_types::HtsResult,
        variant_walker::arguments::arg,
    };
    pub(crate) const ARGUMENTS: &[Argument] = &[
        arg("force-active", "", "Boolean", Bool),
        arg("min-assembly-region-size", "", "Integer", Optional),
        arg("max-assembly-region-size", "", "Integer", Optional),
        arg("active-probability-threshold", "", "Double", Optional),
        arg("max-prob-propagation-distance", "", "Integer", Optional),
        arg("assembly-region-padding", "", "Integer", Optional),
        arg("padding-around-indels", "", "Integer", Optional),
        arg("padding-around-snps", "", "Integer", Optional),
        arg("padding-around-strs", "", "Integer", Optional),
        arg("max-extension-into-assembly-region-padding-legacy", "", "Integer", Optional),
        arg("max-reads-per-alignment-start", "", "Integer", Optional),
        arg("enable-legacy-assembly-region-trimming", "", "Boolean", Bool),
    ];
    impl AssemblyRegionArgumentCollection {
        pub(crate) fn bind(&mut self, env:&mut jni::JNIEnv, field:&Argument, values:&[String])->HtsResult<bool> {
            let value=Value{field,values};
            match field.name {
                "force-active" => self.forceActive = value.flag(env)?,
                "min-assembly-region-size" => self.minAssemblyRegionSize = value.integer(env)?,
                "max-assembly-region-size" => self.maxAssemblyRegionSize = value.integer(env)?,
                "active-probability-threshold" => self.activeProbThreshold = value.double(env)?,
                "max-prob-propagation-distance" => self.maxProbPropagationDistance = value.integer(env)?,
                "assembly-region-padding" => self.assemblyRegionPadding = value.integer(env)?,
                "padding-around-indels" => self.indelPaddingForGenotyping = value.integer(env)?,
                "padding-around-snps" => self.snpPaddingForGenotyping = value.integer(env)?,
                "padding-around-strs" => self.strPaddingForGenotyping = value.integer(env)?,
                "max-extension-into-assembly-region-padding-legacy" => self.maxExtensionIntoRegionPadding = value.integer(env)?,
                "max-reads-per-alignment-start" => self.maxReadsPerAlignmentStart = value.integer(env)?,
                "enable-legacy-assembly-region-trimming" => self.enableLegacyAssemblyRegionTrimming = value.flag(env)?,
                _=>return Ok(false),
            }
            Ok(true)
        }
    }
}
