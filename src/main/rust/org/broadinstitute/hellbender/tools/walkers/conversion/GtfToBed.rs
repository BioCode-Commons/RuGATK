//! GATK 4.7.0.0 GtfToBed for local GENCODE and Ensembl annotations.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    feature_manager_native::{getCodecForFile, Codec},
    feature_walker::FeatureWalker,
    gencode_gtf_field_constants::{GENE_ID, GENE_NAME, TRANSCRIPT_ID},
    gtf_codec::GencodeGtfFeature,
    gtf_info::{GtfInfo, Type},
    queryname_sam::{exception, run_cli},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Interval, SAMSequenceDictionary},
    tribble::index::IndexFactory,
    tribble::readers::{LineIteratorImpl, SynchronousLineReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    cmp::Ordering,
    collections::HashMap,
    ffi::OsStr,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    process::ExitCode,
};

pub const SORT_BY_TRANSCRIPT_LONG_NAME: &str = "sort-by-transcript";
pub const USE_BASIC_TRANSCRIPT_LONG_NAME: &str = "use-basic-transcript";
pub const INPUT_LONG_NAME: &str = "gtf-path";

struct GtfToBed {
    featureInfoMap: HashMap<String, GtfInfo>,
    sequenceDictionary: SAMSequenceDictionary,
    sortByTranscript: bool,
    sortByBasic: bool,
}

struct GtfInfoComparator;

impl GtfInfoComparator {
    fn compare(left: &(i32, String, GtfInfo), right: &(i32, String, GtfInfo)) -> Ordering {
        left.0
            .cmp(&right.0)
            .then_with(|| left.2.getStart().cmp(&right.2.getStart()))
            .then_with(|| left.1.encode_utf16().cmp(right.1.encode_utf16()))
    }
}

impl GtfToBed {
    fn getDrivingFeaturePath(args: &ParsedArguments<'_>) -> HtsResult<HtsPath> {
        HtsPath::new(args.get(INPUT_LONG_NAME).ok_or("Missing GTF path")?).map_err(user)
    }

    fn onTraversalStart(
        args: &ParsedArguments<'_>,
        dictionary: Option<SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        Ok(Self {
            sequenceDictionary: dictionary.ok_or_else(|| {
                user("Sequence Dictionary must be specified (sequence-dictionary).")
            })?,
            featureInfoMap: HashMap::new(),
            sortByTranscript: args.get(SORT_BY_TRANSCRIPT_LONG_NAME) == Some("true"),
            sortByBasic: args.get(USE_BASIC_TRANSCRIPT_LONG_NAME) == Some("true"),
        })
    }

    fn apply(
        &mut self,
        gene: &GencodeGtfFeature,
        transcripts: &[GencodeGtfFeature],
    ) -> HtsResult<()> {
        self.processGeneFeature(gene)?;
        for transcript in transcripts {
            if !self.sortByBasic || transcript.hasBasicTag {
                self.processTranscriptFeature(transcript)?;
            }
        }
        Ok(())
    }

    fn processGeneFeature(&mut self, feature: &GencodeGtfFeature) -> HtsResult<()> {
        self.updateGeneInterval(feature, feature.pos.getStart(), feature.pos.getEnd())
    }

    fn updateGeneInterval(
        &mut self,
        feature: &GencodeGtfFeature,
        start: i32,
        end: i32,
    ) -> HtsResult<()> {
        let id = feature
            .attrs
            .get(GENE_ID)
            .ok_or_else(|| user("Missing GTF gene_id"))?;
        let interval = Interval::new(feature.pos.getContig(), start, end);
        self.featureInfoMap.insert(
            id.clone(),
            GtfInfo::new(interval, Type::GENE, feature.attrs.get(GENE_NAME).cloned()),
        );
        Ok(())
    }

    fn processTranscriptFeature(&mut self, feature: &GencodeGtfFeature) -> HtsResult<()> {
        let id = feature
            .attrs
            .get(TRANSCRIPT_ID)
            .ok_or_else(|| user("Missing GTF transcript_id"))?;
        let pos = &feature.pos;
        let interval = Interval::new(pos.getContig(), pos.getStart(), pos.getEnd());
        self.featureInfoMap.insert(
            id.clone(),
            GtfInfo::new(
                interval,
                Type::TRANSCRIPT,
                feature.attrs.get(GENE_NAME).cloned(),
            ),
        );
        let gene = feature
            .attrs
            .get(GENE_ID)
            .ok_or_else(|| user("Missing GTF gene_id"))?;
        self.updateGeneStart(feature, gene)?;
        self.updateGeneEnd(feature, gene)
    }

    fn updateGeneStart(&mut self, feature: &GencodeGtfFeature, gene: &str) -> HtsResult<()> {
        let info = self.featureInfoMap.get(gene).ok_or_else(|| exception(
            "java.lang.NullPointerException",
            "Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.conversion.GtfInfo.getStart()\" because the return value of \"java.util.Map.get(Object)\" is null"
        ))?;
        if feature.pos.getStart() < info.getStart() {
            self.updateGeneInterval(feature, feature.pos.getStart(), info.getEnd())?;
        }
        Ok(())
    }

    fn updateGeneEnd(&mut self, feature: &GencodeGtfFeature, gene: &str) -> HtsResult<()> {
        let info = self
            .featureInfoMap
            .get(gene)
            .ok_or_else(|| user("Missing GTF gene"))?;
        if feature.pos.getEnd() > info.getEnd() {
            self.updateGeneInterval(feature, info.getStart(), feature.pos.getEnd())?;
        }
        Ok(())
    }

    fn getSortedMap(self) -> HtsResult<Vec<(i32, String, GtfInfo)>> {
        // Java evaluates the comparator only for a list of at least two
        // entries. Both types participate in sorting before output selection.
        let check = self.featureInfoMap.len() > 1;
        let mut entries = Vec::with_capacity(self.featureInfoMap.len());
        for (id, info) in self.featureInfoMap {
            let name = info.getInterval().getContig().unwrap_or("null");
            let index = self.sequenceDictionary.getSequenceIndex(name);
            if check && index < 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("could not get sequence for {name}"),
                ));
            }
            entries.push((index, id, info));
        }
        entries.sort_unstable_by(GtfInfoComparator::compare);
        Ok(entries)
    }

    fn formatBedLine(writer: &mut impl Write, id: &str, info: &GtfInfo) -> io::Result<()> {
        // Preserve the original tool's one-based start column.
        write!(
            writer,
            "{}\t{}\t{}\t{}",
            info.getInterval().getContig().unwrap_or("null"),
            info.getStart(),
            info.getEnd(),
            info.getGeneName().unwrap_or("null")
        )?;
        if info.getType() == Type::TRANSCRIPT {
            write!(writer, ",{id}")?;
        }
        writeln!(writer)
    }

    fn writeToBed(
        path: &Path,
        selectedType: Type,
        sorted: Vec<(i32, String, GtfInfo)>,
    ) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        for (_, id, info) in sorted {
            if info.getType() == selectedType {
                Self::formatBedLine(&mut writer, &id, &info)?;
            }
        }
        writer.flush()
    }

    fn onTraversalSuccess(self, path: &Path) -> HtsResult<()> {
        let selected = if self.sortByTranscript {
            Type::TRANSCRIPT
        } else {
            Type::GENE
        };
        Self::writeToBed(path, selected, self.getSortedMap()?).map_err(|_| {
            exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Error writing to BED file",
            )
        })
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let file = GtfToBed::getDrivingFeaturePath(args)?;
    let output = HtsPath::new(args.get("output").ok_or("Missing BED output")?).map_err(user)?;
    let mut dictionary =
        FeatureWalker::getBestAvailableSequenceDictionary(args).map_err(|mut err| {
            if err.0 == 3 && !err.1.contains("\nRust source: ") {
                err.1.push_str(&format!(
                    "\nRust source: {}",
                    std::panic::Location::caller()
                ));
            }
            err
        })?;
    let path = file.toPath().map_err(user)?;
    let input = File::open(path).map_err(|_| user(file.getURIString()))?;
    let Codec::Gtf(codec) = getCodecForFile(file.getURIString())? else {
        return Err(user(format!(
            "File {} contains features of the wrong type.",
            file.getRawInputString()
        )));
    };
    let using_regions =
        !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
    let index_path = format!("{}.idx", path.display());
    let index = if (using_regions || dictionary.is_none()) && Path::new(&index_path).exists() {
        Some(IndexFactory::loadIndex(&index_path).map_err(user)?)
    } else {
        None
    };
    if dictionary.is_none() {
        dictionary = index
            .as_ref()
            .map(FeatureWalker::indexDictionary)
            .transpose()?;
    }
    let regions = if using_regions {
        Some(FeatureWalker::resolveFeatureIntervals(
            args,
            dictionary.as_ref(),
            index.is_some(),
            file.getRawInputString(),
        )?)
    } else {
        None
    };
    let mut tool = GtfToBed::onTraversalStart(args, dictionary)?;
    if let (Some(index), Some(regions)) = (index, regions) {
        codec.queryGenes(input, &index, &regions, |gene, transcripts| {
            tool.apply(gene, transcripts)
        })?;
    } else {
        let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(input));
        codec.traverseGenes(&mut lines, |gene, transcripts| {
            tool.apply(gene, transcripts)
        })?;
    }

    tool.onTraversalSuccess(output.toPath().map_err(user)?)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let fields = [
        Spec::new(INPUT_LONG_NAME, "", false, false).required(),
        Spec::new("output", "", false, false).required(),
        Spec::new(SORT_BY_TRANSCRIPT_LONG_NAME, "", true, false),
        Spec::new(USE_BASIC_TRANSCRIPT_LONG_NAME, "", true, false),
        Spec::new("sequence-dictionary", "", false, false),
        Spec::new("reference", "R", false, false).taggable(),
        Spec::new("disable-sequence-dictionary-validation", "", true, false),
        Spec::new("intervals", "L", false, true).suppress_file_expansion(),
        Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
        Spec::new("interval-set-rule", "isr", false, false),
        Spec::new("interval-merging-rule", "imr", false, false),
        Spec::new("interval-padding", "ip", false, false),
        Spec::new("interval-exclusion-padding", "ixp", false, false),
        Spec::new("tmp-dir", "", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("verbosity", "", false, false),
    ];
    run_cli(args, &fields, execute)
}
