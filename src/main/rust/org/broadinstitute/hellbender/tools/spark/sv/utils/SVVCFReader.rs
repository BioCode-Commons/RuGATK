//! SV breakpoint locations read from a truth VCF.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    required_interval_argument_collection::checkIndex,
    sv_interval::SVInterval,
    variant_walker::native::user,
};
pub use crate::sv_interval_tree::LabeledSVIntervalTree;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{variantcontext::StructuralVariantType::*, vcf::{VCFFileReader, VCFReader}},
};
use std::collections::BTreeMap;

pub(crate) fn withVariantSource<T>(
    raw: &str, scan: impl FnOnce(&mut VCFFileReader) -> HtsResult<T>,
) -> HtsResult<T> {
    let file = HtsPath::new(raw).map_err(user)?;
    let path = file.toPath().map_err(user)?;
    if !path.try_exists().map_err(user)? {
        return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",file.getURIString())));
    }
    // FeatureDataSource wraps Tribble failures on initialization, while
    // retaining the original codec error and source in the cause chain.
    let mut source = VCFFileReader::withRequirement(&path,false).map_err(|err| {
        if err.get_ref().is_some_and(|e| e.is::<ruhtsjdk::htsjdk::tribble::TribbleException>()) {
            let absolute = std::path::absolute(&path).unwrap_or_else(|_| path.to_path_buf());
            let mut outer = Failure(3,format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Error initializing feature reader for path {}",
                absolute.display()
            ));
            crate::multi_variant_walker_native::appendFeatureReaderCause(&absolute,err,&mut outer);
            outer
        } else {
            user(err)
        }
    })?;
    let result = (|| {
        // FeatureDataSource(String, null, ...) uses the original path as
        // the feature name as well as its source.
        checkIndex(raw, Some(raw), source.isQueryable().map_err(user)?)?;
        scan(&mut source)
    })();
    let closed = source.close().map_err(user);
    let value = result?;
    closed?;
    Ok(value)
}

pub fn readBreakpointsFromTruthVCF(
    truthVCF: &str, dictionary: &SAMSequenceDictionary, padding: i32,
) -> HtsResult<LabeledSVIntervalTree<String>> {
    withVariantSource(truthVCF, |dataSource| {
        let mut breakpoints = BTreeMap::new();
        for record in dataSource.iterator().map_err(user)? {
            let vc = record.map_err(user)?;
            let Some(svType) = vc.getStructuralVariantType().map_err(|e|
                Failure(3,format!("java.lang.IllegalArgumentException: {e}"))
            )? else { continue; };
            let contigID = dictionary.getSequenceIndex(vc.getContig());
            if contigID < 0 {
                return Err(user(format!("VCF contig {} does not appear in dictionary.",vc.getContig())));
            }
            let start = vc.getStart();
            let end = match svType {
                DEL | INV | CNV => vc.getEnd(),
                INS | DUP | BND => start,
            };
            let interval = SVInterval::new(
                contigID, start.wrapping_sub(padding), end.wrapping_add(padding),
            )?;
            breakpoints.insert(interval,vc.getID().to_owned());
        }
        Ok(LabeledSVIntervalTree::new(breakpoints))
    })
}
