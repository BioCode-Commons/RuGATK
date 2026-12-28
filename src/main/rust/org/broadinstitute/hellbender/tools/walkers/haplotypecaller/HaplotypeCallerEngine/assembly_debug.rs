//! HaplotypeCallerEngine's optional assembly state stream. It is opened
//! once per caller and receives only regions that enter local assembly.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    queryname_sam::sam_error,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMRecord},
};
use std::{
    fmt::{self, Write as _},
    io::{self, Write},
    sync::Arc,
};

// OutputStreamWriter buffers encoded bytes. A complete buffer remains
// pending until the next character or explicit close. On abandonment the
// original caller never closes the stream, so do not flush from Drop.
const BUFFER_SIZE: usize = 8192;

pub(crate) struct AssemblyDebugOutStream {
    output: Box<dyn Write + Send>,
    buffer: String,
    header: Arc<SAMFileHeader>,
}

impl AssemblyDebugOutStream {
    pub(crate) fn open(path: &HtsPath, header: &Arc<SAMFileHeader>) -> HtsResult<Self> {
        if !path.getScheme().eq_ignore_ascii_case("file") {
            return Err(Failure(69, format!(
                "Native HaplotypeCaller cannot yet write --debug-assembly-region-state with scheme {}",
                path.getScheme(),
            )));
        }
        let output = path.getOutputStream().map_err(|e| Failure(2, format!(
            "Couldn't write file {} because Provided argument for assembly debug graph location could not be created with exception {}",
            path.getRawInputString(), e.getMessage(),
        )))?;
        Ok(Self {
            output,
            buffer: String::with_capacity(BUFFER_SIZE),
            header: Arc::clone(header),
        })
    }

    pub(super) fn beforeAssembly(
        &mut self,
        span: &SimpleInterval,
        reads: &mut [SAMRecord],
    ) -> HtsResult<()> {
        writeln!(self, "\n\n\n\n{span}\nNumber of reads in region: {}     they are:", reads.len())
            .map_err(writeError)?;
        for read in reads {
            // SAMRecordToGATKReadAdapter.convertToSAMRecord sets the
            // region's header strictly before exposing the read flags.
            read.setHeaderStrict(Arc::clone(&self.header)).map_err(sam_error)?;
            writeln!(self, "{}   {}", read.getReadName().unwrap_or("null"), read.getFlags())
                .map_err(writeError)?;
        }
        Ok(())
    }

    pub(super) fn afterAssembly(&mut self, haplotypes: &[Haplotype]) -> HtsResult<()> {
        writeln!(self, "\nThere were {} haplotypes found. Here they are:", haplotypes.len())
            .map_err(writeError)?;
        let mut names: Vec<_> = haplotypes.iter().map(Haplotype::getDisplayString).collect();
        // Java String.compareTo compares UTF-16 code units. Equal entries
        // produce identical lines and must all be retained.
        names.sort_unstable_by(|left, right| left.encode_utf16().cmp(right.encode_utf16()));
        for name in names {
            writeln!(self, "{name}").map_err(writeError)?;
        }
        Ok(())
    }

    fn writeBuffer(&mut self) -> io::Result<()> {
        let result = self.output.write_all(self.buffer.as_bytes());
        self.buffer.clear();
        result
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        self.writeBuffer().and_then(|()| self.output.flush())
            .map_err(|_| Failure(2, "Error closing debug output stream".into()))
    }
}

fn writeError(_: fmt::Error) -> Failure {
    Failure(2, "Error writing to debug output stream".into())
}

impl fmt::Write for AssemblyDebugOutStream {
    fn write_str(&mut self, mut text: &str) -> fmt::Result {
        while text.len() > BUFFER_SIZE - self.buffer.len() {
            // Never split a UTF-8 scalar between two encoder buffers.
            let mut end = BUFFER_SIZE - self.buffer.len();
            while !text.is_char_boundary(end) {
                end -= 1;
            }
            self.buffer.push_str(&text[..end]);
            self.writeBuffer().map_err(|_| fmt::Error)?;
            text = &text[end..];
        }
        self.buffer.push_str(text);
        Ok(())
    }
}
