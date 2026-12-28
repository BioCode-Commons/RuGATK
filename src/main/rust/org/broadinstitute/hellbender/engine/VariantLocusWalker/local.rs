//! Local gVCF driving reader for VariantLocusWalker. Keep the VCF codec's
//! original records, including reference blocks overlapping either edge.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFHeader, VCFReader},
    },
};
use std::{cell::RefCell, fmt::Display};

fn user(error: impl Display) -> Failure {
    Failure(2, error.to_string())
}

pub(super) struct LocalVCF {
    reader: RefCell<VCFFileReader>,
    pub(super) header: VCFHeader,
    pub(super) input: HtsPath,
    pub(super) indexed: bool,
}
impl LocalVCF {
    pub(super) fn open(name: &str, limited: bool) -> HtsResult<Self> {
        let (input, reader, indexed) =
            crate::feature_data_source_native::variant_track::openVariantFile(
                name, Some("drivingVariantFile"),
            )?;
        let source = Self {
            header: reader.getFileHeader().clone(),
            reader: RefCell::new(reader),
            input,
            indexed,
        };
        if limited {
            source.requireRandomAccess("traversal by intervals")?;
        }
        Ok(source)
    }

    pub(super) fn requireRandomAccess(&self, operation: &str) -> HtsResult<()> {
        if !self.indexed {
            return Err(user(format!(
                "Input {} must support random access to enable {operation}. If it's a file, please index it using the bundled tool IndexFeatureFile",
                self.input.getRawInputString()
            )));
        }
        Ok(())
    }

    pub(super) fn visit(
        &self,
        range: Option<&SimpleInterval>,
        mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if range.is_some() {
            self.requireRandomAccess("queries by interval")?;
        }
        let mut reader = self.reader.try_borrow_mut().map_err(user)?;
        let mut cursor = match range {
            Some(r) => reader.query(r.getContig(), r.getStart(), r.getEnd()),
            None => reader.iterator(),
        }
        .map_err(user)?;
        let result = cursor
            .by_ref()
            .try_for_each(|vc| apply(vc.map_err(super::read_error)?));
        cursor.close();
        result
    }

    pub(super) fn traverseByVariantOwned(
        &self,
        ranges: &[SimpleInterval],
        mut apply: impl FnMut(VariantContext, &VCFHeader) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut visit = |vc: VariantContext| {
            SimpleInterval::validatePositions(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                .map_err(|e| Failure(3, e.to_string()))?;
            apply(vc, &self.header)
        };
        if ranges.is_empty() {
            return self.visit(None, visit);
        }
        self.requireRandomAccess("traversal by intervals")?;
        let mut reader = self.reader.try_borrow_mut().map_err(user)?;
        crate::feature_interval_iterator_native::traverseVariants(&mut reader, ranges, &mut visit)
    }

    pub(super) fn close(self) -> HtsResult<()> {
        self.reader.into_inner().close().map_err(super::read_error)
    }
}
