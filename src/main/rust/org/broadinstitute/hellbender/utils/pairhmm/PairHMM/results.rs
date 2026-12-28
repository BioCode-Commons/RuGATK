//! PairHMM.java debug stream for scalar and vector likelihoods.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hybrid_advi_argument_collection::scientific,
    n2_memory_pairhmm::Read,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMUtils,
};
use std::{io::Write, sync::Mutex};

const BUFFER_SIZE: usize = 8192;
const HEADER: &str = "# hap-bases read-bases read-qual read-ins-qual read-del-qual gcp expected-result";
const EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";

pub(crate) struct ResultsWriter {
    // Preserve the engine's Sync bound even though HTSJDK returns a
    // Send-only stream. Exclusive access uses get_mut without locking.
    output: Mutex<Box<dyn Write + Send>>,
    buffer: String,
    fields: String,
}

impl ResultsWriter {
    pub(crate) fn setAndInitializeDebugOutputStream(path: &HtsPath) -> HtsResult<Box<Self>> {
        if !path.getScheme().eq_ignore_ascii_case("file") {
            return Err(Failure(69, format!(
                "Native HaplotypeCaller cannot yet write --pair-hmm-results-file with scheme {}",
                path.getScheme(),
            )));
        }
        if !path.isPath() {
            return Err(Failure(2, path.getToPathFailureReason()));
        }
        let output = path.getOutputStream().map_err(|e| exception(e.className(), e.getMessage()))?;
        // OutputStreamWriter does not flush on a newline or when dropped
        // following an error in the enclosing engine's constructor.
        let mut buffer = String::with_capacity(BUFFER_SIZE);
        buffer.push_str(HEADER);
        Ok(Box::new(Self { output: Mutex::new(output), buffer, fields: String::new() }))
    }

    pub(crate) fn writeToResultsFileIfApplicable(
        &mut self,
        read: Read<'_>,
        alleleBases: &[u8],
        lk: f64,
        firstAllele: bool,
    ) -> HtsResult<()> {
        // All alleles in this row use the same imputed scores. Convert them
        // once, and finish all four validations before writing the row.
        if firstAllele {
            self.fields.clear();
            self.fields.push(' ');
            self.fields.push_str(&String::from_utf8_lossy(read.bases));
            for scores in [read.quals, read.insertionGOP, read.deletionGOP, read.overallGCP] {
                self.fields.push(' ');
                let text = SAMUtils::phredToFastqRange(scores, 0, scores.len() as i32)
                    .map_err(|e| exception(e.className(), e))?;
                self.fields.push_str(&text);
            }
            self.fields.push(' ');
        }
        let allele = String::from_utf8_lossy(alleleBases);
        let likelihood = scientific(lk);
        for mut text in ["\n", allele.as_ref(), self.fields.as_str(), likelihood.as_str()] {
            // The Java UTF-8 encoder retains a full buffer until a further
            // code point would overflow it. Do not split that code point.
            while text.len() > BUFFER_SIZE - self.buffer.len() {
                let mut end = BUFFER_SIZE - self.buffer.len();
                while !text.is_char_boundary(end) {
                    end -= 1;
                }
                self.buffer.push_str(&text[..end]);
                let output = self.output.get_mut().unwrap_or_else(|e| e.into_inner());
                let write = output.write_all(self.buffer.as_bytes());
                self.buffer.clear();
                write.map_err(|_| exception(EXCEPTION, "Error writing to specified HMM results output stream"))?;
                text = &text[end..];
            }
            self.buffer.push_str(text);
        }
        Ok(())
    }

    pub(crate) fn close(mut self: Box<Self>) -> HtsResult<()> {
        let output = self.output.get_mut().unwrap_or_else(|e| e.into_inner());
        output.write_all(self.buffer.as_bytes()).and_then(|()| output.flush())
            .map_err(|_| exception(EXCEPTION, "Error closing the pairHMM debug output stream"))
    }
}
