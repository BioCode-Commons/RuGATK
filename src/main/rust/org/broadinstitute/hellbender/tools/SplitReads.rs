//! Split one input by the Cartesian product of the selected read-group fields.
#![allow(non_snake_case)]

#[path = "readersplitters/LibraryNameSplitter.rs"]
mod library_name_splitter;
#[path = "readersplitters/ReadGroupIdSplitter.rs"]
mod read_group_id_splitter;
#[path = "readersplitters/ReadGroupSplitter.rs"]
mod read_group_splitter;
#[path = "readersplitters/ReaderSplitter.rs"]
mod reader_splitter;
#[path = "readersplitters/SampleNameSplitter.rs"]
mod sample_name_splitter;

use self::reader_splitter::ReaderSplitter;
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{
        createSAMWriterAt, exception, getHeaderForSAMWriter, sam_error, scalarGATKPath, unsupported, writer_error,
    },
    read_walker_native::sam::{sam_specs, traverse_sam},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::IOUtil, FactorySAMFileWriter, SAMFileHeader, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsString, path::PathBuf, process::ExitCode};

const UNKNOWN_OUT_PREFIX: &str = "unknown";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    Spec::new("split-sample", "SM", true, false),
    Spec::new("split-read-group", "RG", true, false),
    Spec::new("split-library-name", "LB", true, false),
];

pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
    crate::queryname_sam::run_cli_with_usage(
        args, &sam_specs(false, OPTIONS), crate::gkl_bgzf::Level::Writer,
        Some(crate::main_program::ToolUsage::SplitReads), |_| Ok(()),
        |args, _, ()| traverse_sam(
            args,
            &["WellformedReadFilter"],
            |header| SplitReads::onTraversalStart(header, args),
            SplitReads::apply,
            SplitReads::closeTool,
        ),
    )
}

struct SplitReads<'a, 'spec> {
    args: &'a ParsedArguments<'spec>,
    directory: PathBuf,
    pathSpec: HtsPath,
    header: SAMFileHeader,
    splitters: Vec<&'static dyn ReaderSplitter>,
    // Preserve LinkedHashMap iteration order when closing writers.
    outs: Vec<FactorySAMFileWriter<'static>>,
    byKey: HashMap<String, usize>,
    key: String,
}

impl<'a, 'spec> SplitReads<'a, 'spec> {
    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &'a ParsedArguments<'spec>,
    ) -> HtsResult<Self> {
        let raw = scalarGATKPath(args, "output").ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.OUTPUT_DIRECTORY" is null"#,
        ))?;
        let output = HtsPath::new(raw).map_err(|e| Failure(2, e.to_string()))?;
        let directory = output
            .toPath()
            .map_err(|e| Failure(2, e.to_string()))?
            .to_path_buf();
        IOUtil::assertDirectoryIsWritable(&directory).map_err(|e| exception(e.className(), e))?;
        let input = args.values("input");
        if input.len() != 1 {
            return Err(Failure(
                2,
                "This tool only accepts a single SAM/BAM/CRAM as input".into(),
            ));
        }
        let mut splitters: Vec<&'static dyn ReaderSplitter> = Vec::new();
        if args.get("split-sample") == Some("true") {
            splitters.push(&sample_name_splitter::SampleNameSplitter);
        }
        if args.get("split-read-group") == Some("true") {
            splitters.push(&read_group_id_splitter::ReadGroupIdSplitter);
        }
        if args.get("split-library-name") == Some("true") {
            splitters.push(&library_name_splitter::LibraryNameSplitter);
        }
        let mut tool = Self {
            args,
            directory,
            pathSpec: HtsPath::new(input[0].as_str()).map_err(|e| Failure(2, e.to_string()))?,
            header: header.tryClone().map_err(|e| exception(e.className(), e))?,
            splitters,
            outs: Vec::new(),
            byKey: HashMap::new(),
            key: String::new(),
        };
        tool.createWriters(header)?;
        Ok(tool)
    }

    fn createWriters(&mut self, header: &SAMFileHeader) -> HtsResult<()> {
        let lists = self
            .splitters
            .iter()
            .map(|s| s.getSplitsBy(header))
            .collect::<Vec<_>>();
        self.addKey(&lists, 0, &mut String::new())
    }

    fn addKey(
        &mut self,
        lists: &[Vec<Option<&str>>],
        index: usize,
        key: &mut String,
    ) -> HtsResult<()> {
        if index == lists.len() {
            // Preparing a writer mutates the shared header even for a
            // repeated key. Preserve its original LinkedHashMap position.
            if let Some(&slot) = self.byKey.get(key.as_str()) {
                self.outs[slot].close().map_err(writer_error)?;
                self.outs[slot] = self.prepareSAMFileWriter(key)?;
            } else {
                let out = self.prepareSAMFileWriter(key)?;
                self.byKey.insert(key.clone(), self.outs.len());
                self.outs.push(out);
            }
        } else {
            let len = key.len();
            for value in &lists[index] {
                key.push('.');
                key.push_str(value.unwrap_or("null"));
                self.addKey(lists, index + 1, key)?;
                key.truncate(len);
            }
        }
        Ok(())
    }

    fn prepareSAMFileWriter(&mut self, key: &str) -> HtsResult<FactorySAMFileWriter<'static>> {
        if key.contains('/') || key.contains('\0') {
            return Err(unsupported("non-file read-group split key"));
        }
        let name = self
            .pathSpec
            .getBaseName()
            .map_err(|e| Failure(2, e.to_string()))?
            .unwrap_or("");
        let ext = self
            .pathSpec
            .getExtension()
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        let path = self.directory.join(format!("{name}{key}{ext}"));
        createSAMWriterAt("SplitReads", true, self.args, &path, || {
            getHeaderForSAMWriter("SplitReads", &mut self.header, self.args)?;
            self.header
                .tryClone()
                .map_err(|e| exception(e.className(), e))
        })
    }

    fn getKey(&mut self, record: &SAMRecord) -> HtsResult<()> {
        self.key.clear();
        if !self.splitters.is_empty() {
            let group = record.getReadGroup().map_err(sam_error)?.ok_or_else(|| {
                Failure(
                    3,
                    format!(
                        "java.lang.NullPointerException\nRust source: {}:{}",
                        file!(),
                        line!()
                    ),
                )
            })?;
            for splitter in &self.splitters {
                self.key.push('.');
                self.key
                    .push_str(splitter.getSplitBy(group).unwrap_or(UNKNOWN_OUT_PREFIX));
            }
        }
        Ok(())
    }

    fn createUnknownOutOnDemand(&mut self) -> HtsResult<usize> {
        if self.key != ".unknown" {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException",
                format!("Unrecognized attribute value found: {}", self.key),
            ));
        }
        let out = self.prepareSAMFileWriter(".unknown")?;
        let index = self.outs.len();
        self.outs.push(out);
        self.byKey.insert(self.key.clone(), index);
        Ok(index)
    }

    fn apply(&mut self, record: SAMRecord) -> HtsResult<()> {
        self.getKey(&record)?;
        let index = match self.byKey.get(&self.key) {
            Some(&i) => i,
            None => self.createUnknownOutOnDemand()?,
        };
        self.outs[index].addAlignment(record).map_err(writer_error)
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        for writer in &mut self.outs {
            writer.close().map_err(writer_error)?;
        }
        Ok(())
    }
}
