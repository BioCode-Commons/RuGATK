//! VariantsSparkSource local VCF projection for count reductions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::{self, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::util::Locatable;
use std::collections::HashMap;

pub(crate) struct VariantsSparkSource;

impl VariantsSparkSource {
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
