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
}
impl LocalVCF {
    pub(super) fn open(name: &str, limited: bool) -> HtsResult<Self> {
        let input = HtsPath::new(name).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!(
                "Couldn't read file file://{}. Error was: It doesn't exist.",
                std::path::absolute(path).map_err(user)?.display()
            )));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        if limited && !reader.isQueryable().map_err(user)? {
            return Err(user(format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",path.display())));
        }
        Ok(Self {
            header: reader.getFileHeader().clone(),
            reader: RefCell::new(reader),
        })
    }

    pub(super) fn visit(
        &self,
        range: Option<&SimpleInterval>,
        mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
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
        let mut previous: Option<&SimpleInterval> = None;
        for i in 0..ranges.len().max(1) {
            let range = ranges.get(i);
            self.visit(range, |vc| {
                if previous.is_some_and(|r| {
                    r.getContig() == vc.getContig()
                        && r.getEnd() >= vc.getStart()
                        && r.getStart() <= vc.getEnd()
                }) {
                    return Ok(());
                }
                SimpleInterval::validatePositions(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                    .map_err(|e| Failure(3, e.to_string()))?;
                apply(vc, &self.header)
            })?;
            previous = range;
        }
        Ok(())
    }

    pub(super) fn close(self) -> HtsResult<()> {
        self.reader.into_inner().close().map_err(super::read_error)
    }
}
