//! PRE_FILTER_OFF snapshots from HaplotypeCaller. The upstream WIDE_READS is false.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    assembler_off_ramp::Region,
    haplotype_native::Haplotype,
    off_ramp_base::{Info, OffRampBase},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::double;
use std::{
    io::{self, Write},
    path::Path,
};

/// Evidence indices address the original sample group, including reads
/// that are no longer part of the active likelihood matrix.
pub struct Sample<'a> {
    pub name: &'a str,
    pub likelihoods: &'a SampleEvidenceLikelihoods,
    pub reads: &'a [SAMRecord],
}
impl Sample<'_> {
    fn read(&self, id: usize) -> io::Result<&SAMRecord> {
        self.reads
            .get(id)
            .ok_or_else(|| io::ErrorKind::InvalidInput.into())
    }
}
pub struct PreFilterOffRamp {
    output: OffRampBase,
    regions: Vec<Info>,
}
impl PreFilterOffRamp {
    pub fn new(filename: &Path) -> io::Result<Self> {
        Ok(Self {
            output: OffRampBase::new(filename)?,
            regions: Vec::new(),
        })
    }

    pub fn add(
        &mut self,
        loc: &SimpleInterval,
        haplotypes: &[Haplotype],
        samples: &[Sample<'_>],
        regionForGenotyping: Region<'_>,
    ) -> io::Result<()> {
        let mut count = 0_i32;
        for sample in samples {
            if sample.likelihoods.rows().len() != haplotypes.len() {
                return Err(io::ErrorKind::InvalidInput.into());
            }
            count = count.wrapping_add(sample.likelihoods.evidence().len() as i32);
        }
        let mut region = Info::Object(vec![
            ("contig".into(), Info::Text(loc.getContig().into())),
            ("start".into(), Info::Number(loc.getStart())),
            ("end".into(), Info::Number(loc.getEnd())),
        ]);
        OffRampBase::addInfo(
            &mut region,
            "readLikelihoods.haplotypeCount",
            Info::Number(haplotypes.len() as i32),
        )?;
        OffRampBase::addInfo(
            &mut region,
            "readLikelihoods.readCount",
            Info::Number(count),
        )?;
        OffRampBase::addInfo(
            &mut region,
            "readLikelihoods.r4g",
            Info::Text(regionForGenotyping.activeSpan.toString()),
        )?;
        OffRampBase::addInfo(
            &mut region,
            "readLikelihoods.r4gp",
            Info::Text(regionForGenotyping.paddedSpan.toString()),
        )?;
        self.output
            .addHaplotypes(loc, "readLikelihoods.haplotypes", haplotypes)?;
        for sample in samples {
            let path = format!("readLikelihoods.samples.{}", sample.name);
            let info = Info::Object(vec![(
                "readCount".into(),
                Info::Number(sample.likelihoods.evidence().len() as i32),
            )]);
            OffRampBase::addInfo(&mut region, &path, info)?;
            self.addReads(loc, &format!("{path}.reads"), sample)?;
            self.addSampleMatrix(loc, &format!("{path}.matrix"), sample)?;
        }
        self.regions.push(region);
        Ok(())
    }

    fn addReads(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
        sample: &Sample<'_>,
    ) -> io::Result<()> {
        let mut csv = Vec::new();
        writeln!(csv, "name,supp")?;
        for &id in sample.likelihoods.evidence() {
            let read = sample.read(id)?;
            writeln!(
                csv,
                "{},{}",
                read.getReadName().unwrap_or("null"),
                u8::from(read.getSupplementaryAlignmentFlag())
            )?;
        }
        self.output.addEntry(Some(loc), name, csv.as_slice())
    }
    fn addSampleMatrix(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
        sample: &Sample<'_>,
    ) -> io::Result<()> {
        let mut csv = Vec::new();
        write!(csv, "read,supp")?;
        for n in 0..sample.likelihoods.rows().len() {
            write!(csv, ",h{n}")?;
        }
        csv.push(b'\n');
        for (i, &id) in sample.likelihoods.evidence().iter().enumerate() {
            let read = sample.read(id)?;
            write!(
                csv,
                "{},{}",
                read.getReadName().unwrap_or("null"),
                u8::from(read.getSupplementaryAlignmentFlag())
            )?;
            for row in sample.likelihoods.rows() {
                write!(csv, ",{}", double::toString(row[i]))?;
            }
            csv.push(b'\n');
        }
        self.output.addEntry(Some(loc), name, csv.as_slice())
    }
    pub fn close(self) -> io::Result<()> {
        let info = Info::Object(vec![("regions".into(), Info::Array(self.regions))]).toString2()?;
        self.output.close(&info)
    }
}
