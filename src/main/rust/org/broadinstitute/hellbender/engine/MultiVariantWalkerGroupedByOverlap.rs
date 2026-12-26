//! Collect overlapping driving variants in GATK 4.7.0.0 traversal order.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    multi_variant_data_source_native::{describe, MultiVariantDataSource},
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    variant_walker_base_native::{enabled, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{ops::Deref, rc::Rc};

pub(crate) struct NamedVariant {
    pub source: Rc<str>,
    pub variant: VariantContext,
}
impl Deref for NamedVariant {
    type Target = VariantContext;
    fn deref(&self) -> &VariantContext {
        &self.variant
    }
}

pub(crate) struct MultiVariantWalkerGroupedByOverlap {
    currentVariants: Vec<NamedVariant>,
    lastCurrentVariantEnd: i32,
    referenceWindowPadding: i32,
    ignoreReferenceBlocks: bool,
    intervals: Vec<SimpleInterval>,
}
impl MultiVariantWalkerGroupedByOverlap {
    pub(crate) fn beforeTraverse(
        args: &ParsedArguments<'_>,
        base: &VariantWalkerBase,
        referenceWindowPadding: i32,
    ) -> Self {
        Self {
            referenceWindowPadding,
            currentVariants: Vec::new(),
            lastCurrentVariantEnd: 0,
            ignoreReferenceBlocks: enabled(args, "ignore-reference-blocks", false),
            intervals: if enabled(args, "ignore-variants-starting-outside-interval", false) {
                base.getIntervals().to_vec()
            } else {
                Vec::new()
            },
        }
    }

    fn apply(&self, apply: &mut impl FnMut(&[NamedVariant]) -> HtsResult<()>) -> HtsResult<()> {
        // VCFComparator never reads the reference bases. Still validate the
        // window at group delivery, including the final, unwrapped group.
        if self.referenceWindowPadding < 0 {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Reference window starts after the current interval",
            ));
        }
        apply(&self.currentVariants)
    }

    fn isWithinInterval(&self, vc: &VariantContext) -> bool {
        self.intervals.is_empty()
            || self.intervals.iter().any(|i| {
                i.getContig() == vc.getContig()
                    && i.getStart() <= vc.getStart()
                    && i.getEnd() >= vc.getStart()
            })
    }

    pub(crate) fn traverse(
        mut self,
        inputs: &mut MultiVariantDataSource,
        base: &mut VariantWalkerBase,
        mut apply: impl FnMut(&[NamedVariant]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let names = inputs
            .drivingNames()
            .iter()
            .map(|s| Rc::<str>::from(s.as_str()))
            .collect::<Vec<_>>();
        inputs.traverse(base, |vc, src| {
            if !self.isWithinInterval(&vc)
                || (self.ignoreReferenceBlocks && vc.getAlternateAlleles()==[Allele::NON_REF_ALLELE])
            {
                return Ok(());
            }
            // The distance arguments do not expand the overlap group in 4.7.
            if self.currentVariants.first().is_some_and(|first| {
                first.getContig() != vc.getContig() || vc.getStart() > self.lastCurrentVariantEnd
            }) {
                // MultiVariantWalker wraps failures at the incoming variant,
                // unlike the final group delivered by afterTraverse.
                self.apply(&mut apply).map_err(|err| {
                    let cause = match (err.0, &err.1) {
                        (2, msg) if msg.starts_with("Bad input: ") => {
                            format!("org.broadinstitute.hellbender.exceptions.UserException$BadInput: {msg}")
                        }
                        (2, msg) => format!("org.broadinstitute.hellbender.exceptions.UserException: {msg}"),
                        _ => err.1,
                    };
                    exception(
                        "org.broadinstitute.hellbender.exceptions.GATKException",
                        format!("Exception thrown at {}:{} {}\nCaused by: {cause}",
                            vc.getContig(), vc.getStart(), describe(&vc, src))
                    )
                })?;
                self.currentVariants.clear();
            }
            self.lastCurrentVariantEnd = if self.currentVariants.is_empty() {
                vc.getEnd()
            } else {
                self.lastCurrentVariantEnd.max(vc.getEnd())
            };
            let source = names.iter().find(|name| name.as_ref() == src).cloned()
                .ok_or_else(|| Failure(3, "Unknown driving source".into()))?;
            self.currentVariants.push(NamedVariant { source, variant:vc });
            Ok(())
        })?;
        self.afterTraverse(apply)
    }

    fn afterTraverse(
        &self,
        mut apply: impl FnMut(&[NamedVariant]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.currentVariants.is_empty() {
            if warnEnabled() {
                eprintln!("WARN  MultiVariantWalkerGroupedByOverlap - Error: The requested interval contained no data in source VCF files");
            }
            Ok(())
        } else {
            self.apply(&mut apply)
        }
    }
}
