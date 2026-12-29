//! The read-by-haplotype matrix overload. Each call flushes a complete
//! block, including the header-only call when traversal produced no reads.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    annotation_utils_native::formatThreeDecimals,
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    trimmed_reads_reader::TrimmedRead,
};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

pub(crate) struct AlleleLikelihoodWriter {
    pub(crate) output: BufWriter<File>,
}

impl AlleleLikelihoodWriter {
    pub fn new(path: &Path) -> HtsResult<Self> {
        let file = File::create(path).map_err(|_| {
            let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
            Failure(
                2,
                format!(
                    "Couldn't write file {} because Unable to open %s for writing",
                    absolute.display()
                ),
            )
        })?;
        Ok(Self {
            output: BufWriter::new(file),
        })
    }

    pub fn writeAlleleLikelihoodsAsMatrix(
        &mut self,
        likelihoods: &SampleEvidenceLikelihoods,
        reads: &[TrimmedRead],
        names: &[String],
        writeHeader: bool,
        _readCount: i32,
    ) -> io::Result<()> {
        if writeHeader {
            write!(self.output, "Read")?;
            for name in names {
                write!(self.output, "\t{name}")?;
            }
            writeln!(self.output)?;
        }
        for (index, read) in reads.iter().enumerate() {
            write!(
                self.output,
                "{}",
                read.record.getReadName().unwrap_or("null")
            )?;
            for row in likelihoods.rows() {
                write!(self.output, "\t{}", formatThreeDecimals(row[index]))?;
            }
            writeln!(self.output)?;
        }
        self.output.flush()
    }

    pub fn writeError(_: io::Error) -> Failure {
        exception(
            "java.lang.RuntimeException",
            "Unable to write matrix to file",
        )
    }
}
