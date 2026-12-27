//! VariantRecallerResultWriter.java, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::MarginalizedReads,
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord},
    variant::variantcontext::{Allele, VariantContext, VariantType},
};
use rupicard_jdk::java::lang::double;
use std::{
    cmp::Ordering,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub struct VariantRecallerResultWriter {
    pw: BufWriter<File>,
    order: Vec<usize>,
    bases: Vec<u8>,
}

fn io(e: std::io::Error) -> Failure {
    exception("java.io.IOException", e)
}

impl VariantRecallerResultWriter {
    pub fn new(file: &Path) -> HtsResult<Self> {
        let pw = File::create(file).map_err(|err| {
            let path = std::path::absolute(file).unwrap_or_else(|_| file.to_path_buf());
            let reason = err.to_string();
            let reason = reason.split(" (os error ").next().unwrap_or(&reason);
            exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("Unable to open output file: {}\nCaused by: java.io.FileNotFoundException: {} ({reason})", path.display(),file.display()),
            )
        })?;
        Ok(Self {
            pw: BufWriter::new(pw),
            order: Vec::new(),
            bases: Vec::new(),
        })
    }

    pub fn close(self) -> HtsResult<()> {
        self.pw
            .into_inner()
            .map(|_| ())
            .map_err(|e| io(e.into_error()))
    }

    pub fn add(
        &mut self,
        loc: &SimpleInterval,
        vc: &VariantContext,
        alleles: &[Allele],
        matrix: &MarginalizedReads<'_>,
        reads: &[SAMRecord],
        key_lengths: &[usize],
        fileHeader: &SAMFileHeader,
    ) -> HtsResult<()> {
        let out = &mut self.pw;
        write!(out, "#{}:{}", vc.getContig(), vc.getStart()).map_err(io)?;
        if vc.getType() != VariantType::MIXED && vc.getEnd() != vc.getStart() {
            write!(out, "-{}", vc.getEnd()).map_err(io)?;
        }
        write!(out, " {loc}").map_err(io)?;
        for a in alleles {
            write!(out, " {a}").map_err(io)?;
        }
        writeln!(out).map_err(io)?;

        let values = matrix.rows();
        let Some(last) = values.last() else {
            return Ok(());
        };
        // Preserve insertion order for ties, using the last likelihood as in Java.
        // Sort evidence indices only; no second copy of the matrix is needed.
        self.order.clear();
        self.order.extend(
            (0..matrix.evidence().len())
                .filter(|&i| values.iter().any(|row| row[i] != f64::NEG_INFINITY)),
        );
        self.order.sort_by(|&a, &b| {
            let (x, y) = (last[b], last[a]);
            match (x.is_nan(), y.is_nan()) {
                (true, true) => Ordering::Equal,
                (true, false) => Ordering::Greater,
                (false, true) => Ordering::Less,
                _ => x.total_cmp(&y),
            }
        });
        'row: for &col in &self.order {
            let i = matrix.evidence()[col];
            let read = &reads[i];
            let start = read.getAlignmentStart();
            if read.getReferenceName() != vc.getContig() || start > vc.getStart() {
                continue;
            }
            let end = read.getAlignmentEnd().map_err(sam_error)?;
            if end < vc.getEnd() {
                continue;
            }
            let bases = read.getReadBases().unwrap_or_default();
            self.bases.clear();
            let mut readOfs = 0;
            for pos in vc.getStart()..=vc.getEnd() {
                readOfs = Self::getOffsetOnRead(read, pos - start)?;
                if readOfs < 0 {
                    continue 'row;
                }
                self.bases.push(*bases.get(readOfs as usize).ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {readOfs} out of bounds for length {}", bases.len()),
                    )
                })?);
            }
            if self.bases.is_empty() {
                continue;
            }
            let rev = read.getReadNegativeStrandFlag();
            let offset = if rev {
                read.getReadLength() - readOfs - 1 + read.getUnclippedEnd().map_err(sam_error)?
                    - end
            } else {
                readOfs + start - read.getUnclippedStart().map_err(sam_error)?
            };
            write!(
                out,
                "{} {} {} {} {}",
                read.getReadName().unwrap_or("null"),
                key_lengths[i],
                u8::from(read.getDuplicateReadFlag()),
                u8::from(rev),
                read.getMappingQuality()
            )
            .map_err(io)?;
            for row in values {
                write!(out, " {}", double::toString(row[col])).map_err(io)?;
            }
            let rg = read
                .getReadGroup()
                .map_err(sam_error)?
                .and_then(|group| group.getId())
                .and_then(|id| fileHeader.getReadGroup(id))
                .ok_or_else(|| exception("java.lang.NullPointerException", "missing read group"))?;
            out.write_all(b" ").map_err(io)?;
            out.write_all(&self.bases).map_err(io)?;
            writeln!(out, " {offset} {}", rg.getSample().unwrap_or("null")).map_err(io)?;
        }
        Ok(())
    }

    pub fn getOffsetOnRead(read: &SAMRecord, initialOfs: i32) -> HtsResult<i32> {
        let mut readOfs = 0;
        let mut ofs = initialOfs;
        // Preserve the read-consuming comparison before the reference update,
        // including at insertions and around deleted bases.
        for elem in read.getCigar().map_err(sam_error)?.getCigarElements() {
            let op = elem.getOperator();
            if op.consumesReadBases() {
                if ofs < elem.getLength() {
                    return Ok(readOfs + ofs);
                }
                readOfs += elem.getLength();
            }
            if op.consumesReferenceBases() {
                ofs -= elem.getLength();
            }
        }
        Ok(-1)
    }
}
