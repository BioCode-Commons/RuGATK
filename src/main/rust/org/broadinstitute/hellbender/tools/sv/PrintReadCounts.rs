//! One counts table per sample, in the order given by the driving header.
#![allow(non_snake_case)]
use crate::{
    copy_number_metadata::Metadata,
    count_codec,
    depth_evidence::DepthEvidence,
    failure::{Failure, HtsResult},
    feature_walker::{DrivingType, FeatureWalker},
    simple_count::SimpleCount,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMReadGroupRecord, SAMSequenceDictionary, SAMTextHeaderCodec,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    fmt::Write as _,
    fs::File,
    io::{BufWriter, Write},
    process::ExitCode,
};

pub const INPUT_ARGNAME: &str = "input-counts";
pub const OUTPUT_PREFIX_ARGNAME: &str = "output-prefix";
pub const OUTPUT_FILES_ARGNAME: &str = "output-file-list";
const FIELDS: &[Spec<'static>] = &[
    Spec::new(INPUT_ARGNAME, "F", false, false).required(),
    Spec::new(OUTPUT_PREFIX_ARGNAME, "", false, false),
    Spec::new(OUTPUT_FILES_ARGNAME, "O", false, false),
];

struct PrintReadCounts {
    writers: Vec<BufWriter<File>>,
    sampleNames: Vec<String>,
    line: String,
}

impl PrintReadCounts {
    fn createWriter(
        name: &str,
        header: &SAMFileHeader,
        prefix: &str,
        list: &mut Option<BufWriter<File>>,
        listPath: &str,
    ) -> HtsResult<BufWriter<File>> {
        let filename = format!("{prefix}{name}.counts.tsv");
        if let Some(out) = list {
            writeln!(out, "{name}\t{filename}")
                .map_err(|_| user(format!("Can't write to list of output files {listPath}")))?;
        }
        let file = File::create(&filename)
            .map_err(|_| user(format!("Can't open {filename} for output.")))?;
        let mut writer = BufWriter::new(file);
        SAMTextHeaderCodec::new()
            .encodeWithVersion(&mut writer, header, true)
            .map_err(|_| user(format!("Can't write header to {filename}")))?;
        writer
            .write_all(b"CONTIG\tSTART\tEND\tCOUNT\n")
            .map_err(|_| user(format!("Can't writer column header to {filename}")))?;
        Ok(writer)
    }

    fn initializeWriter(name: &str, dict: &SAMSequenceDictionary) -> HtsResult<SAMFileHeader> {
        let mut header = SimpleSampleMetadata::new(name)?.toHeader();
        header.setSequenceDictionary(dict.clone());
        Ok(header)
    }

    fn initializeWriters(
        names: &[String],
        dict: &SAMSequenceDictionary,
        mut create: impl FnMut(&str, &SAMFileHeader) -> HtsResult<()>,
    ) -> HtsResult<()> {
        // SAMTextHeaderCodec emits each header synchronously. The dictionary
        // is identical for every sample, so only replace the read group.
        let mut header = SAMFileHeader::withSequenceDictionary(dict.clone());
        for name in names {
            let mut group = SAMReadGroupRecord::new("GATKCopyNumber");
            group.setSample(Some(name));
            header.setReadGroups([group]);
            create(name, &header)?;
        }
        Ok(())
    }

    fn onTraversalStart(
        w: &FeatureWalker,
        args: &ParsedArguments,
        single: bool,
    ) -> HtsResult<Self> {
        let sampleNames = w.header.getSampleNames();
        // A reference or a tabix index can drive traversal, but only a master
        // dictionary (--sequence-dictionary) can replace a missing output header.
        let dict = w
            .header
            .getDictionary()
            .or_else(|| {
                if args.has("sequence-dictionary") {
                    w.dictionary.as_ref()
                } else {
                    None
                }
            })
            .ok_or_else(|| {
                user("No dictionary available.  Supply one with --sequence-dictonary.")
            })?;
        let prefix = args.get(OUTPUT_PREFIX_ARGNAME).unwrap_or("");
        let listPath = args.get(OUTPUT_FILES_ARGNAME);
        let openError = |_| {
            user(format!(
                "Can't open list of output files {}",
                listPath.unwrap_or("null")
            ))
        };
        let mut list = listPath
            .map(File::create)
            .transpose()
            .map_err(openError)?
            .map(BufWriter::new);
        let mut writers = Vec::with_capacity(sampleNames.len());
        let mut create = |name: &str, header: &SAMFileHeader| -> HtsResult<()> {
            writers.push(Self::createWriter(
                name,
                header,
                prefix,
                &mut list,
                listPath.unwrap_or("null"),
            )?);
            Ok(())
        };
        if single {
            let sample = sampleNames
                .first()
                .ok_or_else(|| user("Input file has no header."))?;
            create(sample, &Self::initializeWriter(sample, dict)?)?;
        } else {
            Self::initializeWriters(sampleNames, dict, create)?;
        }
        if let Some(mut out) = list {
            out.flush().map_err(openError)?;
        }
        Ok(Self {
            writers,
            sampleNames: sampleNames.to_owned(),
            line: String::new(),
        })
    }

    fn applySimpleCount(&mut self, feature: SimpleCount) -> HtsResult<()> {
        self.line.clear();
        count_codec::encode(&feature, &mut self.line);
        self.line.push('\n');
        self.writers[0]
            .write_all(self.line.as_bytes())
            .map_err(|_| user("Can't write record to output."))
    }

    fn applyDepthEvidence(&mut self, feature: &DepthEvidence) -> HtsResult<()> {
        // SimpleCount stores one-based inclusive positions, unlike the on-disk
        // RD text format. Encode the interval once for every sample in this row.
        self.line.clear();
        let _ = write!(
            self.line,
            "{}\t{}\t{}\t",
            feature.getContig(),
            feature.getStart(),
            feature.getEnd()
        );
        let len = self.line.len();
        let counts = feature.getCounts();
        for (i, out) in self.writers.iter_mut().enumerate() {
            let count = counts.get(i).ok_or_else(|| Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", counts.len()
            )))?;
            self.line.truncate(len);
            let _ = writeln!(self.line, "{count}");
            out.write_all(self.line.as_bytes()).map_err(|_| {
                user(format!(
                    "Can't write to output file for sample {}",
                    self.sampleNames[i]
                ))
            })?;
        }
        Ok(())
    }

    fn onTraversalSuccess(self) -> HtsResult<()> {
        for (mut writer, name) in self.writers.into_iter().zip(self.sampleNames) {
            writer
                .flush()
                .map_err(|_| user(format!("Failed to close output file for sample {name}")))?;
        }
        Ok(())
    }
}

fn run(mut w: FeatureWalker, args: &ParsedArguments) -> HtsResult<()> {
    let single = w.header.getClassName() == "SimpleCount";
    let mut tool = PrintReadCounts::onTraversalStart(&w, args, single)?;
    if single {
        w.traverseCounts(|f| tool.applySimpleCount(f))?;
    } else {
        w.traverseDepthRef(|f| tool.applyDepthEvidence(f))?;
    }
    tool.onTraversalSuccess()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(FeatureWalker::instanceMain(
        args,
        FIELDS,
        INPUT_ARGNAME,
        DrivingType::CountsOrDepth,
        run,
    ))
}
