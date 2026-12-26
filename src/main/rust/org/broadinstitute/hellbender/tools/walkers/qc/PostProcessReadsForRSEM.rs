//! GATK 4.7.0.0 PostProcessReadsForRSEM for local queryname inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{
        createSAMWriter, exception, openAligned, reader_error, run_cli, sam_error, writer_error,
    },
    read_pair::ReadPair,
    read_walker_native::{mapped, Filter},
};
use ruhtsjdk::htsjdk::samtools::{
    CigarOperator, FactorySAMFileWriter, SAMRecord, SAMRecordQueryNameComparator,
    SAMSequenceDictionary, SamReadIterator, SamReader, SortOrder,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("input", "I", false, true).required(),
    Spec::new("read-index", "", false, true),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("reference", "R", false, false),
    Spec::new("create-output-bam-index", "OBI", true, false),
    Spec::new("create-output-bam-md5", "OBM", true, false),
    Spec::new(
        "add-output-sam-program-record",
        "add-output-sam-program-record",
        true,
        false,
    ),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    Spec::new("read-filter", "RF", false, true),
    Spec::new("inverted-read-filter", "XRF", false, true),
    Spec::new("disable-read-filter", "DF", false, true),
    Spec::new("disable-tool-default-read-filters", "", true, false),
];

#[derive(Default)]
struct PostProcessReadsForRSEM {
    totalOutputPair: i32,
    notBothMapped: i32,
    chimera: i32,
    unsupportedCigar: i32,
    warnings: bool,
    info: bool,
    check_order: bool,
    order_failed: bool,
    previous_name: Option<String>,
}

fn filter_warning(message: impl std::fmt::Display) {
    // The descriptor is initialized before the command's verbosity takes effect.
    let date = rupicard_jdk::java::util::date::now_string();
    let time = date.split_ascii_whitespace().nth(3).unwrap_or_default();
    let millis = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .subsec_millis();
    eprintln!("{time}.{millis:03} WARN  GATKReadFilterPluginDescriptor - {message}");
}

fn mateStart(read: &SAMRecord) -> HtsResult<i32> {
    if !read.getReadPairedFlag() {
        return Err(exception(
            "java.lang.IllegalStateException",
            "Cannot get mate information for an unpaired read",
        ));
    }
    Ok(
        if read.getMateUnmappedFlag().map_err(sam_error)? || read.getMateReferenceName() == "*" {
            0
        } else {
            read.getMateAlignmentStart()
        },
    )
}

impl PostProcessReadsForRSEM {
    fn getDefaultReadFilters<'a>(
        args: &'a ParsedArguments<'_>,
    ) -> HtsResult<Vec<(Filter<'a>, bool)>> {
        const DEFAULT: &str = "NotSupplementaryAlignmentReadFilter";
        let mut filters = Vec::new();
        let disabled = args.values("disable-read-filter");
        for name in disabled {
            if name != DEFAULT {
                filter_warning(format_args!(
                    "Disabled filter ({name}) is not enabled by this tool"
                ));
            }
        }
        let default_enabled = args.get("disable-tool-default-read-filters") != Some("true")
            && !disabled.iter().any(|f| f == DEFAULT);
        if default_enabled {
            filters.push((Filter::NotSupplementaryAlignment, false));
        }
        for (key, inverted) in [("read-filter", false), ("inverted-read-filter", true)] {
            for name in args.values(key) {
                let filter = Filter::parse(name, args, 10, i32::MAX).map_err(|e| {
                    if e.0 == 69 {
                        Failure(1, format!("Unrecognized read filter name: {name}"))
                    } else {
                        e
                    }
                })?;
                if name == DEFAULT && !inverted && default_enabled {
                    filter_warning(format_args!(
                        "Redundant enabled filter ({name}) is enabled for this tool by default"
                    ));
                    continue;
                }
                filters.push((filter, inverted));
            }
        }
        Ok(filters)
    }

    fn traverse(
        &mut self,
        reads: SamReadIterator<'_>,
        dict: &SAMSequenceDictionary,
        filters: &[(Filter<'_>, bool)],
        writer: &mut FactorySAMFileWriter<'_>,
    ) -> HtsResult<()> {
        let mut current: Option<ReadPair> = None;
        'reads: for next in reads {
            let read = next.map_err(reader_error)?;
            for (filter, inverted) in filters {
                if filter.test(&read, dict, *inverted)? == *inverted {
                    continue 'reads;
                }
            }
            if let Some(pair) = current.as_mut() {
                if read.getReadName() == Some(pair.getName()) {
                    pair.add(read)?;
                    continue;
                }
            }
            if let Some(pair) = current.take() {
                self.writeReads(pair, writer)?;
            } else {
                // 4.7.0.0 increments on constructing the first group as well
                // as after each accepted output pair.
                self.totalOutputPair = self.totalOutputPair.wrapping_add(1);
            }
            current = Some(ReadPair::new(read)?);
        }
        if let Some(pair) = current {
            self.writeReads(pair, writer)?;
        }
        Ok(())
    }

    fn warn(&self, message: impl std::fmt::Display) {
        if self.warnings {
            eprintln!("WARN PostProcessReadsForRSEM - {message}");
        }
    }

    fn passesRSEMFilter(&mut self, first: &SAMRecord, second: &SAMRecord) -> HtsResult<bool> {
        if !mapped(first) || !mapped(second) {
            self.notBothMapped = self.notBothMapped.wrapping_add(1);
            return Ok(false);
        }
        if first.getReferenceName() != second.getReferenceName() {
            self.chimera = self.chimera.wrapping_add(1);
            return Ok(false);
        }
        let one_m = |read: &SAMRecord| -> HtsResult<bool> {
            let cigar = read.getCigar().map_err(sam_error)?;
            Ok(
                matches!(cigar.getCigarElements(),[element] if element.getOperator()==CigarOperator::M),
            )
        };
        if !one_m(first)? || !one_m(second)? {
            self.unsupportedCigar = self.unsupportedCigar.wrapping_add(1);
            return Ok(false);
        }
        Ok(true)
    }

    fn writeReads(
        &mut self,
        mut pair: ReadPair,
        writer: &mut FactorySAMFileWriter<'_>,
    ) -> HtsResult<()> {
        // The upstream null-mate warning dereferences read1 even at ERROR.
        let mut first=pair.firstOfPair.take().ok_or_else(||exception("java.lang.NullPointerException",
            "Cannot invoke \"org.broadinstitute.hellbender.utils.read.GATKRead.getName()\" because \"read1\" is null"))?;
        let Some(second) = pair.secondOfPair.take() else {
            self.warn(format_args!(
                "read1 or read2 is null. This read will not be output. {}",
                pair.getName()
            ));
            return Ok(());
        };
        if !self.passesRSEMFilter(&first, &second)? {
            return Ok(());
        }
        // For SAM output the presorted checker compares only the read name.
        // Each ReadPair has exactly one name by construction. Retain this key
        // once instead of cloning the previous full SAMRecord for every mate.
        if self.check_order {
            let name = pair.getName();
            if self
                .previous_name
                .as_deref()
                .is_some_and(|last| SAMRecordQueryNameComparator::compareReadNames(last, name) > 0)
            {
                // Preserve header validation before the order error, as in
                // SAMFileWriterImpl.prepare_alignment. The original checker
                // replaces its predecessor before reporting both keys.
                first
                    .setHeaderStrict(
                        writer
                            .getFileHeader()
                            .map(|header| header.tryClone())
                            .transpose()
                            .map_err(|e| exception(e.className(), e))?
                            .map(std::sync::Arc::new),
                    )
                    .map_err(sam_error)?;
                self.order_failed = true;
                return Err(exception("java.lang.IllegalArgumentException",format!("Alignments added out of order in SAMFileWriterImpl.addAlignment for null. Sort order is queryname. Offending records are at [{name}] and [{name}]")));
            }
            let previous = self.previous_name.get_or_insert_with(String::new);
            previous.clear();
            previous.push_str(name);
        }
        writer.addAlignment(first).map_err(writer_error)?;
        writer.addAlignment(second).map_err(writer_error)?;
        self.totalOutputPair = self.totalOutputPair.wrapping_add(1);
        for (a, b) in self.groupSecondaryReads(pair.getSecondaryAlignments())? {
            if self.passesRSEMFilter(a, b)? {
                writer.addAlignment(a.clone()).map_err(writer_error)?;
                writer.addAlignment(b.clone()).map_err(writer_error)?;
                self.totalOutputPair = self.totalOutputPair.wrapping_add(1);
            }
        }
        Ok(())
    }

    fn groupSecondaryReads<'a>(
        &self,
        records: &'a [SAMRecord],
    ) -> HtsResult<Vec<(&'a SAMRecord, &'a SAMRecord)>> {
        if records.is_empty() {
            return Ok(Vec::new());
        }
        let (mut left, mut right) = (Vec::new(), Vec::new());
        for record in records {
            if record.getReadPairedFlag() && record.getFirstOfPairFlag().map_err(sam_error)? {
                left.push(record);
            } else {
                right.push(record);
            }
        }
        // Java groupingBy has no entry for an absent side.
        if left.is_empty() || right.is_empty() {
            let field = if left.is_empty() {
                "read1Reads"
            } else {
                "read2Reads"
            };
            return Err(exception(
                "java.lang.NullPointerException",
                format!("Cannot invoke \"java.util.List.size()\" because \"{field}\" is null"),
            ));
        }
        if left.len() != right.len() {
            self.warn(format_args!(
                "Num read1s != num read2s among the secondary alignments; {}",
                records[0].getReadName().unwrap_or("null")
            ));
            return Ok(Vec::new());
        }
        let mut result = Vec::with_capacity(left.len());
        for a in left {
            let mut matches = Vec::new();
            for &b in &right {
                if mapped(a)
                    && mapped(b)
                    && a.getReferenceName() == b.getReferenceName()
                    && b.getAlignmentStart() == mateStart(a)?
                    && mateStart(b)? == a.getAlignmentStart()
                {
                    matches.push(b);
                }
            }
            match matches.as_slice() {
                [b] => result.push((a, *b)),
                [] => self.warn(format_args!(
                    "Mate not found for the secondary alignment {}",
                    a.getReadName().unwrap_or("null")
                )),
                _ => self.warn(format_args!(
                    "Multiple mates found for the secondary alignment {}",
                    a.getReadName().unwrap_or("null")
                )),
            }
        }
        Ok(result)
    }

    fn onTraversalSuccess(&self) {
        if self.info {
            eprintln!(
                "INFO PostProcessReadsForRSEM - Total read pairs output: {}",
                self.totalOutputPair
            );
            eprintln!(
                "INFO PostProcessReadsForRSEM - Read pairs filtered due to unmapped mate: {}",
                self.notBothMapped
            );
            eprintln!(
                "INFO PostProcessReadsForRSEM - Read pairs filtered due to chimeric alignment: {}",
                self.chimera
            );
            eprintln!("INFO PostProcessReadsForRSEM - Read pairs filtered due to a cigar element not supported by RSEM: {}",self.unsupportedCigar);
        }
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let filters = PostProcessReadsForRSEM::getDefaultReadFilters(args)?;
    let (mut reader, header) = openAligned(args)?;
    crate::queryname_sam::prepareSAMInput(&mut reader, args, &args.values("input")[0], 1);
    if header.getSortOrder() != SortOrder::queryname {
        return Err(Failure(2, "Input must be query-name sorted.".into()));
    }
    let level = args.get("verbosity").unwrap_or("INFO");
    let mut tool = PostProcessReadsForRSEM {
        warnings: level != "ERROR",
        info: matches!(level, "INFO" | "DEBUG"),
        ..Default::default()
    };
    let shared = reader.getSharedFileHeader().ok_or("Missing read header")?;
    let mut writer = createSAMWriter("PostProcessReadsForRSEM", true, header, args)?;
    if args.get("output").is_some_and(|path| {
        std::path::Path::new(path)
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("sam"))
    }) {
        tool.check_order = true;
        writer.setSortOrderChecking(false).map_err(writer_error)?;
    }
    let result = reader.iterator().map_err(reader_error).and_then(|reads| {
        let dict = shared.getSequenceDictionary();
        tool.traverse(reads, dict, &filters, &mut writer)
    });
    if result.is_ok() {
        tool.onTraversalSuccess();
    }
    // An ordering failure aborts HTSJDK's async SAM sink without flushing
    // its pending bytes. A traversal error still calls closeTool normally.
    if !tool.order_failed {
        writer.close().map_err(writer_error)?;
    }
    result?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
