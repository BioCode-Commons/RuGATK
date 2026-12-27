//! Removed command names and their replacement advice in GATK 4.7.0.0.
#![allow(non_snake_case)]

pub struct DeprecatedToolsRegistry;

impl DeprecatedToolsRegistry {
    pub fn getToolDeprecationInfo(toolName: &str) -> Option<String> {
        let (version, replacement) = match toolName {
            "IndelRealigner" | "RealignerTargetCreator" => (
                "4.0.0.0",
                "Please use GATK3 to run this tool",
            ),
            "CNNScoreVariants" => (
                "4.6.1.0",
                "Please use the replacement tool NVScoreVariants instead, which produces virtually identical results",
            ),
            "CNNVariantTrain" | "CNNVariantWriteTensors" => (
                "4.6.1.0",
                concat!(
                    "Please use a version of GATK prior to 4.6.1.0 to run this tool, ",
                    "or wait for the forthcoming Pytorch-based training tool for NVScoreVariants to be released"
                ),
            ),
            _ => return None,
        };
        Some(format!("{toolName} is no longer included in GATK as of version {version}. {replacement}"))
    }
}
