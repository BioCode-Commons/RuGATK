//! Validation-only alternative to Main for native application tests.
//! No validator appears as a tool in the public command registry.
#![allow(non_snake_case)]
use crate::{
    command_line_argument_validator::{
        CommandLineArgumentValidator as Validator, ValidationResult,
    },
    failure::Failure,
};

pub struct CommandLineArgumentValidatorMain;
impl CommandLineArgumentValidatorMain {
    pub fn main(argv: &[String]) -> Result<(), Failure> {
        Self::validateCommandLine(argv).map(|_| ())
    }

    /// Validate through the target parser. Never fall back to running an
    /// unadapted command or accepting its arguments unchecked.
    pub fn validateCommandLine(argv: &[String]) -> ValidationResult {
        let (tool, args) = argv
            .split_first()
            .ok_or_else(|| Failure(1, "Missing command name".into()))?;
        let _config = crate::main_program::parseArgsForConfigSetup(argv)?;
        #[cfg(feature = "native-picard")]
        if let Some(target) = crate::main_program::validation_picard_tool(tool) {
            return Validator::picard(target).instanceMain(args);
        }
        let target = match tool.as_str() {
            "CountReads" | "CountBases" | "FlagStat" => Validator::new(tool, |raw| {
                crate::read_walker_native::validate_counter(tool, raw)
            }),
            "LocalAssembler" => Validator::new(tool, crate::local_assembler::validate_args),
            "Mutect2" => Validator::new(tool, crate::mutect2::validate_args),
            "ReadsPipelineSpark" => {
                Validator::new(tool, crate::reads_pipeline_spark::validate_args)
            }
            "HaplotypeCaller" | "HaplotypeCallerSpark" => Validator::new(tool, |raw| {
                crate::haplotype_caller_engine_native::validate_args(tool, raw)
            }),
            _ if crate::main_program::uses_spark_driver(tool) => {
                Validator::new(tool, |raw| crate::gatk_spark_tool::validate_args(tool, raw))
            }
            _ if crate::main_program::validation_known_tool(tool) => {
                return Err(Failure(
                    69,
                    format!("No validation-only adapter for {tool}"),
                ))
            }
            _ => return Err(Failure(1, format!("Unknown tool {tool}"))),
        };
        target.instanceMain(args)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check(line: &str) -> ValidationResult {
        CommandLineArgumentValidatorMain::validateCommandLine(
            &line
                .split_whitespace()
                .map(str::to_owned)
                .collect::<Vec<_>>(),
        )
    }
    #[test]
    fn no_work_or_output_from_validation() {
        let v = Validator::new("Probe", |args| Ok(args == ["--probe"]));
        assert!(v.instanceMain(&["--probe".into()]).unwrap());
        assert_eq!(v.doWork().unwrap_err().0, 3);
        assert!(check("CountReads -I nonexistent.bam -O no-such-parent/count.txt").unwrap());
        assert!(check("CountReads").is_err());
        assert!(check("NoSuchRegisteredCommand").is_err());
        assert!(
            check("HaplotypeCallerSpark -I r.bam -R ref.fa -O unavailable-dir/out.vcf").unwrap()
        );
        assert!(check("ReadsPipelineSpark -I r.bam -R ref.fa -O out.vcf").is_err());
        assert!(
            check("ReadsPipelineSpark -I r.bam -R ref.fa -O out.vcf --known-sites known.vcf")
                .unwrap()
        );
        assert!(check("CountReadsSpark -I missing.bam").unwrap());
        assert!(check("CountReadsSpark --no-such-option").is_err());
        assert!(!check("HaplotypeCaller --help").unwrap());
    }
    #[cfg(feature = "native-picard")]
    #[test]
    fn native_picard_uses_its_own_parser() {
        assert!(check("BuildBamIndex -I missing.bam -O no-such-parent/out.bai").unwrap());
        assert!(check("BuildBamIndex --not-an-option").is_err());
    }
}
