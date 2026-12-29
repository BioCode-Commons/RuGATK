//! GATK's concise matrix overload. A reference score is recorded only when
//! that allele first becomes the best-scoring allele in the scan.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_writer_native::AlleleLikelihoodWriter,
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    annotation_utils_native::formatThreeDecimals, haplotype_native::Haplotype,
    trimmed_reads_reader::TrimmedRead,
};
use std::io::{self, Write};

pub(crate) struct ConciseAlleleLikelihoodWriter(pub AlleleLikelihoodWriter);
impl ConciseAlleleLikelihoodWriter {
    pub fn writeAlleleLikelihoodsAsMatrix(
        &mut self,
        likelihoods: &SampleEvidenceLikelihoods,
        reads: &[TrimmedRead],
        names: &[String],
        haplotypes: &[Haplotype],
        writeHeader: bool,
        _readCount: i32,
    ) -> io::Result<()> {
        let output = &mut self.0.output;
        if writeHeader {
            writeln!(
                output,
                "Read\tBest_hap\tBest_score\tDiff_from_second\tDiff_from_ref"
            )?;
        }
        for (index, read) in reads.iter().enumerate() {
            let mut bestHap = "";
            let mut bestScore = f64::NEG_INFINITY;
            let mut secondBestScore = f64::NEG_INFINITY;
            let mut refScore = f64::NEG_INFINITY;
            for (allele, row) in likelihoods.rows().iter().enumerate() {
                let newScore = row[index];
                if newScore > bestScore {
                    secondBestScore = bestScore;
                    bestScore = newScore;
                    bestHap = &names[allele];
                    if haplotypes[allele].isReference() {
                        refScore = newScore;
                    }
                } else if newScore > secondBestScore {
                    secondBestScore = newScore;
                }
            }
            writeln!(
                output,
                "{}\t{bestHap}\t{}\t{}\t{}",
                read.record.getReadName().unwrap_or("null"),
                formatThreeDecimals(bestScore),
                formatThreeDecimals(bestScore - secondBestScore),
                formatThreeDecimals(bestScore - refScore)
            )?;
        }
        output.flush()
    }
}
