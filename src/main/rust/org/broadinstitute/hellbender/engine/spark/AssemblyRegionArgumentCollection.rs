use crate::failure::{Failure, HtsResult};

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

use crate::variant_walker_base_native::enabled;
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
pub(crate) fn integer(args: &ParsedArguments<'_>, key: &str, default: i32) -> HtsResult<i32> {
    args.get(key).map_or(Ok(default), |s| {
        crate::apply_bqsr_unique_arguments::integer(key, s)
    })
}
pub(crate) fn double(args: &ParsedArguments<'_>, key: &str, default: f64) -> HtsResult<f64> {
    args.get(key).map_or(Ok(default), |s| rupicard_jdk::java::lang::double::parseDouble(&rupicard_jdk::java::lang::j_str::JStr::from(s))
        .map_err(|_| Failure(1, format!("Argument {key} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."))))
}
impl AssemblyRegionArgumentCollection {
    pub(crate) fn fromArguments(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let mut regionArgs = AssemblyRegionArgumentCollection::default();
        regionArgs.maxReadsPerAlignmentStart = integer(args, "max-reads-per-alignment-start", 50)?;
        regionArgs.minAssemblyRegionSize = integer(args, "min-assembly-region-size", 50)?;
        regionArgs.maxAssemblyRegionSize = integer(args, "max-assembly-region-size", 300)?;
        regionArgs.assemblyRegionPadding = integer(args, "assembly-region-padding", 100)?;
        regionArgs.activeProbThreshold = double(args, "active-probability-threshold", 0.002)?;
        regionArgs.maxProbPropagationDistance = integer(args, "max-prob-propagation-distance", 50)?;
        regionArgs.indelPaddingForGenotyping = integer(args, "padding-around-indels", 75)?;
        regionArgs.snpPaddingForGenotyping = integer(args, "padding-around-snps", 20)?;
        regionArgs.strPaddingForGenotyping = integer(args, "padding-around-strs", 75)?;
        regionArgs.maxExtensionIntoRegionPadding = integer(
            args,
            "max-extension-into-assembly-region-padding-legacy",
            25,
        )?;
        regionArgs.enableLegacyAssemblyRegionTrimming =
            enabled(args, "enable-legacy-assembly-region-trimming", false);
        regionArgs.forceActive = enabled(args, "force-active", false);
        regionArgs.validate().map_err(|mut e| {
            e.0 = 1;
            e
        })?;
        Ok(regionArgs)
    }
}
