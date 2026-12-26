//! Stage the binary locus table and its accompanying GATK STR files.
#![allow(non_snake_case)]
use crate::{
    dragstr_locus::DragstrLocus, dragstr_locus_utils::SitesWriter, failure::HtsResult,
    queryname_sam::exception, str_decimation_table::STRDecimationTable,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMSequenceDictionary, SAMSequenceDictionaryCodec},
};
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};
pub(crate) struct StagingDirectory(pub(crate) PathBuf);
impl StagingDirectory {
    pub(crate) fn new(tmp: Option<&Path>) -> io::Result<Self> {
        let base = tmp.map(Path::to_owned).unwrap_or_else(std::env::temp_dir);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        for i in 0..128 {
            let dir = base.join(format!("STRTableFileBuilder{}-{i}", std::process::id()));
            match builder.create(&dir) {
                Ok(()) => return Ok(Self(dir)),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        }
        Err(io::ErrorKind::AlreadyExists.into())
    }
}
impl Drop for StagingDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
pub(crate) struct STRTableFileBuilder {
    sitesWriter: SitesWriter,
    dir: StagingDirectory,
    pub(crate) decimationTable: STRDecimationTable,
    totalCounts: Vec<Vec<i64>>,
    emittedCounts: Vec<Vec<i64>>,
    maxPeriod: usize,
    maxRepeatLength: usize,
}
fn log(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        rupicard_jdk::java::lang::math::log_with_reciprocal(
            x,
            crate::math_utils_native::reciprocalEstimate,
        )
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.ln()
    }
}
impl STRTableFileBuilder {
    pub(crate) fn newInstance(
        dictionary: &SAMSequenceDictionary,
        decimationTable: STRDecimationTable,
        text: bool,
        maxPeriod: usize,
        maxRepeatLength: usize,
        tmp: Option<&Path>,
    ) -> io::Result<Self> {
        let dir = StagingDirectory::new(tmp)?;
        let sitesWriter = SitesWriter::binaryWriter(&dir.0, text)?;
        let mut dict = BufWriter::new(File::create(dir.0.join("reference.dict"))?);
        SAMSequenceDictionaryCodec::new(&mut dict).encode(dictionary)?;
        dict.flush()?;
        decimationTable.print(BufWriter::new(File::create(dir.0.join("decimation.txt"))?))?;
        let totalCounts = vec![vec![0; maxRepeatLength + 1]; maxPeriod + 1];
        Ok(Self {
            sitesWriter,
            dir,
            decimationTable,
            emittedCounts: totalCounts.clone(),
            totalCounts,
            maxPeriod,
            maxRepeatLength,
        })
    }
    pub(crate) fn decimate(&mut self, p: usize, repeats: usize) {
        self.totalCounts[p][repeats.min(self.maxRepeatLength)] += 1;
    }
    pub(crate) fn emit(&mut self, r: &DragstrLocus, id: &str) -> io::Result<()> {
        let p = r.period as usize;
        let k = r.getRepeats().min(self.maxRepeatLength);
        self.totalCounts[p][k] += 1;
        self.emittedCounts[p][k] += 1;
        self.sitesWriter.writeRecord(r, id)
    }
    fn writeSummary(&self, cmd: &str) -> io::Result<()> {
        use rupicard_jdk::java::lang::{double::toString, math::round_f64};
        let mut out = BufWriter::new(File::create(self.dir.0.join("summary.txt"))?);
        let rule = "#".repeat(90);
        writeln!(
            out,
            "{rule}\n# STRTableSummary\n# ---------------------------------------"
        )?;
        writeln!(
            out,
            "# maxPeriod = {}\n# maxRepeatLength = {}\n# commandLine = {cmd}\n{rule}",
            self.maxPeriod, self.maxRepeatLength
        )?;
        writeln!(out,"period\trepeatLength\ttotalCounts\temittedCounts\tintendedDecimation\tactualDecimation")?;
        let invLog2 = 1.0 / log(2.0);
        for p in 1..=self.maxPeriod {
            for k in (if p == 1 { 1 } else { 2 })..=self.maxRepeatLength {
                let total = self.totalCounts[p][k];
                let emitted = self.emittedCounts[p][k];
                let decimation = self.decimationTable.decimationBit(p, k);
                let actual = if total > 0 {
                    invLog2 * (log(total as f64) - log(emitted as f64))
                } else {
                    0.0
                };
                let rounded = round_f64(actual * 100.0) as f64 / 100.0;
                writeln!(
                    out,
                    "{p}\t{k}\t{total}\t{emitted}\t{decimation}\t{}",
                    toString(rounded)
                )?;
            }
        }
        out.flush()
    }
    pub(crate) fn store(mut self, raw: &str, cmd: &str) -> HtsResult<()> {
        self.sitesWriter.flush().map_err(user)?;
        self.writeSummary(cmd).map_err(user)?;
        let path = HtsPath::new(raw).map_err(user)?;
        let output = File::create(path.toPath().map_err(user)?).map_err(|_| {
            exception(
                "java.lang.RuntimeException",
                format!(
                    "Could not open output stream for {raw} (as URI {})",
                    path.getURI()
                ),
            )
        })?;
        crate::zip_utils::zip(&self.dir.0, output).map_err(user)
    }
}
