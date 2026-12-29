use super::{bai_analyzer, crai_analyzer, cram_analyzer, exception, GATKPath, HtsResult, IO, RUNTIME};
use crate::cram_issue8768_analyzer::file_error;
use std::{fs::File, io::{BufWriter, Write}};

pub(super) enum HTSAnalyzer {
    Bai,
    Crai,
    Cram(i64),
}

impl HTSAnalyzer {
    pub(super) fn analyze(self, input: &GATKPath<'_>, output: Option<&GATKPath<'_>>) -> HtsResult<()> {
        if let Self::Bai = self {
            bai_analyzer::doAnalysis(input, output)?;
            println!();
            return Ok(());
        }
        // The stream-backed analyzers open their output before their input.
        // Flush partial reports on errors. A blank line ends successful ones.
        let path = output.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "outputPath" is null"#,
        ))?.toPath()?;
        let mut buffer = BufWriter::new(File::create(path).map_err(|e| {
            file_error(IO, &path.to_string_lossy(), e)
        })?);
        let result = match self {
            Self::Crai => crai_analyzer::doAnalysis(input.asHtsPath(), &mut buffer),
            Self::Cram(limit) => cram_analyzer::doAnalysis(input.asHtsPath(), &mut buffer, limit),
            Self::Bai => unreachable!(),
        };
        if result.is_ok() { writeln!(buffer).map_err(|e| exception(RUNTIME, e))?; }
        buffer.flush().map_err(|e| exception(RUNTIME, e))?;
        result
    }
}
