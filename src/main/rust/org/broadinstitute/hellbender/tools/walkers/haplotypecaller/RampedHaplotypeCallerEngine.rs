//! Local ramp creation and shutdown within the experimental HC engine.
//! The ordinary caller owns traversal, reference access and read processing.
#![allow(non_snake_case)]
use crate::{
    assembler_off_ramp::AssemblerOffRamp,
    failure::{Failure, HtsResult},
    post_assembler_on_ramp::PostAssemblerOnRamp,
    post_filter_on_ramp::PostFilterOnRamp,
    pre_filter_off_ramp::PreFilterOffRamp,
    queryname_sam::exception,
    ramped_haplotype_caller_argument_collection::{
        OffRampTypeEnum as Off, OnRampTypeEnum as On, RampedHaplotypeCallerArgumentCollection,
    },
};
use std::{io, path::Path};

fn missingFile() -> Failure {
    exception("java.lang.RuntimeException", "rampFile must be specified")
}
fn invalidOrder() -> Failure {
    exception(
        "java.lang.IllegalArgumentException",
        "an on ramp, if present, must be before the off ramp",
    )
}
fn wrap(e: io::Error) -> Failure {
    exception(
        "java.lang.RuntimeException",
        format!("java.io.IOException: {e}"),
    )
}
fn openOutput(path: &Path, e: io::Error) -> Failure {
    if e.raw_os_error().is_none() {
        return wrap(e);
    }
    let message = e.to_string();
    let reason = message
        .split_once(" (os error ")
        .map_or(message.as_str(), |(msg, _)| msg);
    exception(
        "java.lang.RuntimeException",
        format!(
            "java.io.FileNotFoundException: {} ({reason})",
            path.display()
        ),
    )
}
fn openInput(path: &Path, e: io::Error) -> Failure {
    if e.kind() == io::ErrorKind::NotFound && e.raw_os_error().is_some() {
        exception(
            "java.lang.RuntimeException",
            format!("java.nio.file.NoSuchFileException: {}", path.display()),
        )
    } else {
        wrap(e)
    }
}

#[derive(Default)]
pub struct RampedHaplotypeCallerEngine {
    pub preFilterOffRamp: Option<PreFilterOffRamp>,
    pub postFilterOnRamp: Option<PostFilterOnRamp>,
    pub preAssemblerOffRamp: Option<AssemblerOffRamp>,
    pub postAssemblerOffRamp: Option<AssemblerOffRamp>,
    pub postAssemblerOnRamp: Option<PostAssemblerOnRamp>,
}
impl RampedHaplotypeCallerEngine {
    pub fn buildRamps(
        rpArgs: &RampedHaplotypeCallerArgumentCollection,
        tmpDir: &Path,
    ) -> HtsResult<Self> {
        let mut result = Self::default();
        let off = rpArgs.offRampType.unwrap_or(Off::NONE);
        // The output file is created before validation of the input ramp.
        // A later setup failure leaves it unfinalized, as in the Java engine.
        if off != Off::NONE {
            let path = rpArgs.offRampFile.as_deref().ok_or_else(missingFile)?;
            let error = |e| openOutput(path, e);
            match off {
                Off::PRE_FILTER_OFF => {
                    result.preFilterOffRamp = Some(PreFilterOffRamp::new(path).map_err(error)?)
                }
                Off::POST_ASSEMBLER_OFF => {
                    result.postAssemblerOffRamp =
                        Some(AssemblerOffRamp::open(path, tmpDir).map_err(error)?)
                }
                Off::PRE_ASSEMBLER_OFF => {
                    result.preAssemblerOffRamp =
                        Some(AssemblerOffRamp::open(path, tmpDir).map_err(error)?)
                }
                Off::NONE => {}
            }
        }
        let on = rpArgs.onRampType.unwrap_or(On::NONE);
        if on != On::NONE {
            let path = rpArgs.onRampFile.as_deref().ok_or_else(missingFile)?;
            let error = |e| openInput(path, e);
            match on {
                On::POST_FILTER_ON => {
                    if off == Off::PRE_FILTER_OFF {
                        return Err(invalidOrder());
                    }
                    result.postFilterOnRamp = Some(PostFilterOnRamp::new(path).map_err(error)?);
                }
                On::POST_ASSEMBLER_ON => {
                    if off != Off::NONE {
                        return Err(invalidOrder());
                    }
                    result.postAssemblerOnRamp =
                        Some(PostAssemblerOnRamp::open(path, tmpDir, error)?);
                }
                On::NONE => {}
            }
        }
        Ok(result)
    }

    /// Run only after the ordinary HC shutdown has completed.
    pub fn tearRamps(self) -> HtsResult<()> {
        if let Some(ramp) = self.preFilterOffRamp {
            ramp.close().map_err(wrap)?;
        }
        if let Some(ramp) = self.postFilterOnRamp {
            ramp.close();
        }
        if let Some(ramp) = self.preAssemblerOffRamp {
            ramp.closeWith(wrap)?;
        }
        if let Some(ramp) = self.postAssemblerOffRamp {
            ramp.closeWith(wrap)?;
        }
        if let Some(ramp) = self.postAssemblerOnRamp {
            ramp.close();
        }
        Ok(())
    }
}

impl RampedHaplotypeCallerEngine {
    /// First stage of a fresh call-region context, before any on/off ramp.
    /// Unlike ordinary HC this stage retains events in the left padding.
    pub fn prepare<R: std::borrow::Borrow<ruhtsjdk::htsjdk::samtools::SAMRecord>>(
        context: &crate::haplotype_caller_engine_native::RegionPreparation<'_>,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<
            Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>,
        >,
        alleles: impl FnOnce() -> HtsResult<
            Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>,
        >,
    ) -> HtsResult<crate::haplotype_caller_engine_native::RegionDecision> {
        context.prepareWithBound(reads, supportVariants, alleles, None)
    }
}

impl RampedHaplotypeCallerEngine {
    /// Log the original region before prepare() restricts it to a sample.
    pub fn logCallRegion<R: std::borrow::Borrow<ruhtsjdk::htsjdk::samtools::SAMRecord>>(
        args: &RampedHaplotypeCallerArgumentCollection,
        context: &crate::haplotype_caller_engine_native::RegionPreparation<'_>,
        reads: &[R],
        info: impl FnMut(&str),
    ) -> HtsResult<()> {
        let Some(debug) = args.rampsDebugReads.as_deref() else {
            return Ok(());
        };
        let message = format!(
            "callRegion entered: AssemblyRegion {} active?={} nReads={}",
            context.span,
            context.isActive,
            reads.len()
        );
        crate::ramp_utils::logReads(Some(debug), &message, reads, info)
    }
}
