//! Test entry point for the argument parser of an existing command.
//! The adapter stores only a parser. No command body is reachable through it.
#![allow(non_snake_case)]
use crate::failure::Failure;

pub type ValidationResult = Result<bool, Failure>;

pub struct CommandLineArgumentValidator<'a> {
    target: &'a str,
    parse: Box<dyn Fn(&[String]) -> ValidationResult + 'a>,
}

impl<'a> CommandLineArgumentValidator<'a> {
    pub fn new(target: &'a str, parse: impl Fn(&[String]) -> ValidationResult + 'a) -> Self {
        Self {
            target,
            parse: Box::new(parse),
        }
    }

    #[cfg(feature = "native-picard")]
    pub fn picard(target: &'a str) -> Self {
        Self::new(target, move |argv| {
            rupicard::cli::validate_gatk_args(target, argv).map_err(|reason| Failure(1, reason))
        })
    }

    /// Return the parser decision. Help and version requests do not start a tool.
    pub fn instanceMain(&self, argv: &[String]) -> ValidationResult {
        (self.parse)(argv)
    }

    pub fn doWork(&self) -> Result<(), Failure> {
        Err(Failure(
            3,
            format!(
                "Attempt to call the doWork method on the validator test tool \"{}\" directly.",
                self.target
            ),
        ))
    }
}
