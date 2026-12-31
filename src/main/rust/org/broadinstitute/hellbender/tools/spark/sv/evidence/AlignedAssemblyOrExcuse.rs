//! Assembly identifiers, interval reports and SAM conversion for SV callers.
#![allow(non_snake_case)]

pub fn formatAssemblyID(assemblyId: i32) -> String {
    format!("asm{assemblyId:06}")
}

fn formatContigID(contigIdx: i32) -> String {
    format!("tig{contigIdx:05}")
}

pub fn formatContigName(assemblyId: i32, contigIdx: i32) -> String {
    format!(
        "{}:{}",
        formatAssemblyID(assemblyId),
        formatContigID(contigIdx)
    )
}

#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub use output::*;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
mod output {
    pub use crate::fermi_lite_assembly_handler::AlignedAssemblyOrExcuse;
    use crate::{
        bwa_mem_alignment_utils::toSAMStreamForRead,
        failure::{Failure, HtsResult},
        gatk_spark_tool::createFile,
        sv_annotation_utils::getSampleId,
        sv_interval::SVInterval,
    };
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMFileWriterFactory, SAMReadGroupRecord, SAMRecord, SAMRecordComparator,
        SAMRecordCoordinateComparator, SAMRecordQueryNameComparator, SortOrder,
    };
    use std::{
        collections::HashMap,
        io::{BufWriter, Write},
        sync::Arc,
    };
    fn failure(e: impl std::fmt::Display) -> Failure {
        Failure(3, e.to_string())
    }
    impl AlignedAssemblyOrExcuse {
        pub fn getAssemblyId(&self) -> i32 {
            match self {
                Self::Aligned { interval_id, .. } | Self::Excuse { interval_id, .. } => {
                    *interval_id
                }
            }
        }
        pub fn getErrorMessage(&self) -> Option<&str> {
            match self {
                Self::Excuse { message, .. } => Some(message),
                _ => None,
            }
        }
        pub fn isNotFailure(&self) -> bool {
            self.getErrorMessage().is_none()
        }
    }
    pub fn writeIntervalFile(
        path: &str,
        header: &SAMFileHeader,
        intervals: &[SVInterval],
        results: &[AlignedAssemblyOrExcuse],
    ) -> HtsResult<()> {
        let by_id: HashMap<_, _> = results.iter().map(|r| (r.getAssemblyId(), r)).collect();
        let mut out = BufWriter::new(createFile(path)?);
        for (i, iv) in intervals.iter().enumerate() {
            let seq = header
                .getSequenceDictionary()
                .getSequenceByIndex(iv.contig)
                .ok_or("Unknown contig")?
                .getSequenceName()
                .ok_or("Missing reference sequence name")?;
            let label = match by_id.get(&(i as i32)) {
                None => "unknown".to_string(),
                Some(AlignedAssemblyOrExcuse::Excuse { message, .. }) => message.clone(),
                Some(AlignedAssemblyOrExcuse::Aligned {
                    assembly,
                    seconds_in_assembly,
                    ..
                }) => format!(
                    "produced {} contigs in {} secs.",
                    assembly.contigs.len(),
                    seconds_in_assembly
                ),
            };
            writeln!(out, "{i}\t{seq}:{}-{}\t{label}", iv.start, iv.end).map_err(failure)?;
        }
        out.flush().map_err(failure)
    }
    // Keep each contig's alignments together until the consumer chooses how
    // to handle unmapped, secondary and supplementary records.
    pub(crate) fn forEachAssemblyContig(
        results: &[AlignedAssemblyOrExcuse],
        clean: &Arc<SAMFileHeader>,
        group: &SAMReadGroupRecord,
        mut consume: impl FnMut(Vec<SAMRecord>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let names: Vec<String> = clean
            .getSequenceDictionary()
            .getSequences()
            .iter()
            .map(|s| {
                s.getSequenceName()
                    .map(str::to_owned)
                    .ok_or_else(|| failure("Missing reference sequence name"))
            })
            .collect::<HtsResult<_>>()?;
        for result in results {
            let AlignedAssemblyOrExcuse::Aligned {
                assembly,
                interval_id,
                alignments,
                ..
            } = result
            else {
                continue;
            };
            if assembly.contigs.len() != alignments.len() {
                return Err(failure("Assembly and alignment counts differ"));
            }
            for (i, (c, list)) in assembly.contigs.iter().zip(alignments).enumerate() {
                let name = super::formatContigName(*interval_id, i as i32);
                let hits: Vec<_> = list.iter().map(|x| x.asAlignment()).collect();
                let records =
                    toSAMStreamForRead(&name, &c.sequence, &hits, clean, &names, Some(group))?
                        .collect::<HtsResult<Vec<_>>>()?;
                consume(records)?;
            }
        }
        Ok(())
    }
    pub fn assemblyRecords(
        results: &[AlignedAssemblyOrExcuse],
        header: &SAMFileHeader,
        sort: SortOrder,
    ) -> HtsResult<(Arc<SAMFileHeader>, Vec<SAMRecord>)> {
        let mut group = SAMReadGroupRecord::new("GATKSVContigAlignments");
        group.setSample(getSampleId(header)?);
        let mut clean =
            SAMFileHeader::withSequenceDictionary(header.getSequenceDictionary().clone());
        clean.setReadGroups([group]);
        clean.setSortOrder(sort);
        let clean = Arc::new(clean);
        let mut records = Vec::new();
        forEachAssemblyContig(
            results,
            &clean,
            clean
                .getReadGroups()
                .first()
                .ok_or("Missing assembly read group")?,
            |batch| {
                records.extend(batch);
                Ok(())
            },
        )?;
        let mut issue = None;
        records.sort_by(|a, b| {
            let cmp = match sort {
                SortOrder::coordinate => SAMRecordCoordinateComparator::new().compare(a, b),
                _ => SAMRecordQueryNameComparator::new().compare(a, b),
            };
            cmp.unwrap_or_else(|e| {
                issue = Some(failure(e));
                0
            })
            .cmp(&0)
        });
        if let Some(e) = issue {
            return Err(e);
        }
        Ok((clean, records))
    }
    pub fn writeAssemblySAMFile(
        path: &str,
        results: &[AlignedAssemblyOrExcuse],
        header: &SAMFileHeader,
        sort: SortOrder,
    ) -> HtsResult<()> {
        let (clean, records) = assemblyRecords(results, header, sort)?;
        let mut factory = SAMFileWriterFactory::new();
        factory.setCreateIndex(path.ends_with(".bam") && sort == SortOrder::coordinate);
        let mut writer = factory
            .makeSAMOrBAMWriter(clean, true, path)
            .map_err(failure)?;
        let result = records
            .into_iter()
            .try_for_each(|r| writer.addAlignment(r).map_err(failure));
        result.and(writer.close().map_err(failure))
    }
}
