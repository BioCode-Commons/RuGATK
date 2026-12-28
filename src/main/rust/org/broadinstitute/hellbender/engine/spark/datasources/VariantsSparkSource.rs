//! VariantsSparkSource local VCF sources and count projections.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::{self, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::util::Locatable;
use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFHeader, VCFReader};
use std::collections::HashMap;

pub(crate) struct VariantsSparkSource;

impl VariantsSparkSource {
    pub(crate) fn getHeader(vcf: &str) -> HtsResult<(VCFFileReader, VCFHeader)> {
        let spec = HtsPath::new(vcf).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        let reader = VCFFileReader::withRequirement(path,false).map_err(|e| {
            if !path.exists() {
                user(format!("Failed to read VCF header from {vcf}\n Caused by:{vcf} (No such file or directory)"))
            } else if spec.isBam() || e.to_string().contains("No VCF header") {
                Failure(3,format!("htsjdk.tribble.TribbleException$InvalidHeader: Your input file has a malformed header: No VCF header found in {vcf}"))
            } else { user(format!("Failed to read VCF header from {vcf}\n Caused by:{e}")) }
        })?;
        let header = reader.getHeader().clone();
        Ok((reader, header))
    }

    /// Full-context projection for a whole local VCF. Keep the parsed header
    /// with these records so an output writer need not reopen the file.
    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn getParallelVariantContextsWithHeader(
        vcf: &str,
    ) -> HtsResult<(Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>, VCFHeader)> {
        let spec = HtsPath::new(vcf).map_err(user)?;
        if !spec.toPath().map_err(user)?.exists() {
            return Err(Failure(3,format!("java.lang.RuntimeException: java.io.FileNotFoundException: File {vcf} does not exist")));
        }
        let (mut reader, header) = Self::getHeader(vcf)?;
        let records = reader.iterator().map_err(user)?
            .map(|item| item.map_err(user)).collect::<HtsResult<Vec<_>>>();
        let closed = reader.close().map_err(user);
        let records = records?;
        closed?;
        Ok((records, header))
    }

    pub(crate) fn getParallelVariantContexts(
        vcf: &str,
        intervals: Option<&[SimpleInterval]>,
    ) -> HtsResult<i64> {
        let spec = HtsPath::new(vcf).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !path.exists() {
            return Err(Failure(3,format!("java.lang.RuntimeException: java.io.FileNotFoundException: File {vcf} does not exist")));
        }
        // HtsjdkVariantsRddStorage tests overlap with the union. A variant
        // spanning two disjoint query intervals contributes a single record.
        let mut ranges = HashMap::<&str, Vec<(i32, i32)>>::new();
        for region in intervals.unwrap_or_default() {
            ranges
                .entry(region.getContig())
                .or_default()
                .push((region.getStart(), region.getEnd()));
        }
        let mut reader = native::open(path.to_str().ok_or("Invalid VCF path")?, false)?;
        let mut count = 0i64;
        for item in native::cursor(&mut reader, None)? {
            let variant = item.map_err(user)?;
            if intervals.is_some() {
                let Some(contig) = variant.getContig() else {
                    continue;
                };
                let Some(regions) = ranges.get(contig) else {
                    continue;
                };
                let left = regions.partition_point(|&(_, end)| end < variant.getStart());
                if regions
                    .get(left)
                    .is_none_or(|&(start, _)| start > variant.getEnd())
                {
                    continue;
                }
            }
            count = count.wrapping_add(1);
        }
        reader.close().map_err(user)?;
        Ok(count)
    }
}
