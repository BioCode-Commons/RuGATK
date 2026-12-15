#![allow(non_snake_case)]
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
    pub fn validate(&self) -> crate::reference_types::HtsResult<()> {
        use crate::reference_types::Failure;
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
