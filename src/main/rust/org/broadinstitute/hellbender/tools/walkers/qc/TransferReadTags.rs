//! GATK 4.7.0.0 TransferReadTags.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{
        createSAMWriter, exception, openAligned, reader_error, scalarGATKPath, unsupported,
        writer_error,
    },
    read_query_name_comparator::ReadQueryNameComparator,
    read_walker_native::open_reader,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMFileHeader, SAMRecord, SAMTagValue, SamReadIterator, SamReader,
    SortOrder,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{ffi::OsStr, process::ExitCode};
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("unmapped-sam", "", false, false).taggable().required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("read-tags", "", false, true).required(),
    Spec::new("input", "I", false, true),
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
    Spec::new("disable-bam-index-caching", "", true, false),
];

fn getAttributeAsString(record: &SAMRecord, tag: &str) -> HtsResult<String> {
    if !matches!(tag.as_bytes(), [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric()) {
        return Err(exception("java.lang.IllegalArgumentException", format!("Read attribute {tag} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/")));
    }
    let value = record
        .getAttribute(tag)
        .map_err(|e| exception(e.className(), e))?
        .ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "The attribute is empty: read {}",
                    record.getReadName().unwrap_or("null")
                ),
            )
        })?;
    Ok(match value {
        SAMTagValue::String(s) => s.clone(),
        SAMTagValue::Byte(v) => v.to_string(),
        SAMTagValue::Short(v) => v.to_string(),
        SAMTagValue::Integer(v) => v.to_string(),
        SAMTagValue::Long(v) => v.to_string(),
        SAMTagValue::Float(v) => double::floatToString(*v),
        SAMTagValue::Character(v) => String::from_utf16_lossy(&[*v]),
        SAMTagValue::ByteArray(v) => {
            String::from_utf8(v.toVec()).map_err(|_| unsupported("non-UTF-8 byte array tag"))?
        }
        _ => {
            return Err(unsupported(
                "Java object identity strings for non-byte array tags",
            ))
        }
    })
}

fn updateReadTags(
    mut targetRead: SAMRecord,
    originRead: &SAMRecord,
    tags: &[String],
) -> HtsResult<SAMRecord> {
    // Ownership of the target has transferred from the iterator. No other
    // consumer retains the read that Java copied before applying these edits.
    for tag in tags {
        let value = getAttributeAsString(originRead, tag)?;
        targetRead
            .setAttribute(tag.as_str(), SAMTagValue::String(value))
            .map_err(|e| exception(e.className(), e))?;
    }
    Ok(targetRead)
}

struct TransferReadTags<'a> {
    readTags: &'a [String],
    transfer_group_to_sam: bool,
    transfer_group_to_bam: bool,
    writer: FactorySAMFileWriter<'static>,
    currentUnmappedRead: Option<SAMRecord>,
    queryNameComparator: ReadQueryNameComparator,
}

impl<'a> TransferReadTags<'a> {
    fn onTraversalStart(
        header: SAMFileHeader,
        has_target: bool,
        origin: &mut SamReadIterator<'_>,
        args: &'a ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        let currentUnmappedRead = origin.next().transpose().map_err(reader_error)?;
        if currentUnmappedRead.is_none() {
            if has_target {
                return Err(Failure(
                    2,
                    "Unmapped sam iterator is empty and aligned sam iterator is not.".into(),
                ));
            }
            if crate::logging_utils::warnEnabled() {
                crate::gatk_annotation_plugin_native::warning(
                    "TransferReadTags",
                    format_args!("Input data contains no reads.  Output will also contain no reads."),
                );
            }
        }
        // The output field is a File. Java calls getAbsolutePath before
        // constructing the GATKPath passed to the shared SAM writer.
        let output = args.get("output").filter(|&s| s != "null").ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.io.File.getAbsolutePath()" because "this.outSamFile" is null"#,
            )
        })?;
        let writer = createSAMWriter("TransferReadTags", false, header, args)?;
        let readTags = args.values("read-tags");
        let ext = std::path::Path::new(output).extension();
        let rg_only = matches!(readTags, [tag] if tag == "RG");
        let transfer_group_to_sam = rg_only && ext.is_some_and(|e| e.eq_ignore_ascii_case("sam"));
        let transfer_group_to_bam = rg_only && ext.is_some_and(|e| e.eq_ignore_ascii_case("bam"));
        Ok(Self {
            writer,
            readTags,
            currentUnmappedRead,
            transfer_group_to_sam,
            transfer_group_to_bam,
            queryNameComparator: ReadQueryNameComparator,
        })
    }

    fn traverse(
        &mut self,
        alignedSamIterator: &mut std::iter::Peekable<SamReadIterator<'_>>,
        unmappedSamIterator: &mut SamReadIterator<'_>,
    ) -> HtsResult<()> {
        let Some(current) = self.currentUnmappedRead.as_mut() else {
            return Ok(());
        };
        let mut scratch = Vec::new();
        let single_group = self.transfer_group_to_sam || self.transfer_group_to_bam;
        'target: for record in alignedSamIterator {
            let mut target = record.map_err(reader_error)?;
            loop {
                let diff = if single_group {
                    target.compare_pending_bam_names(current)
                } else {
                    None
                };
                let diff = match diff {
                    Some(order) => order as i32,
                    None => self
                        .queryNameComparator
                        .compareReadNames(&target, current)?,
                };
                if diff == 0 {
                    // For one absent RG the immutable source value can be
                    // copied directly to the owned BAM backing. Keep the
                    // ordinary getters for every exceptional or edited list.
                    let appended = single_group
                        && current.pending_group_and_program().is_some_and(|(rg, _)| {
                            rg.is_some_and(|group| {
                                if self.transfer_group_to_bam {
                                    target.try_insert_bam_read_group(group, &mut scratch)
                                } else {
                                    target.try_append_missing_read_group(group)
                                }
                            })
                        });
                    let updated = if appended {
                        target
                    } else {
                        updateReadTags(target, current, self.readTags)?
                    };
                    self.writer.addAlignment(updated).map_err(writer_error)?;
                    // Upstream deliberately keeps the first origin record for
                    // every target bearing this name, including its mate.
                    break;
                }
                if diff < 0 {
                    return Err(exception("java.lang.IllegalStateException", format!(
                        "A read found in the aligned bam is not found in the unmapped bam. This tool assumes reads in both input files are query-name sorted lexicographically (i.e. by Picard SortSam but not by samtools sort): aligned read = {}, unmapped read = {}",
                        target.getReadName().unwrap_or("null"), current.getReadName().unwrap_or("null"))));
                }
                // An exhausted origin with diff > 0 leaves that target unwritten.
                // A missing name strictly inside the stream is an error above.
                let Some(next) = unmappedSamIterator.next() else {
                    continue 'target;
                };
                *current = next.map_err(reader_error)?;
            }
        }
        Ok(())
    }

    fn onTraversalSuccess(mut self) -> HtsResult<()> {
        self.writer.close().map_err(writer_error)?;
        println!("Tool returned:\nSUCCESS");
        Ok(())
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let (mut aligned, header) = openAligned(args)?;
    crate::queryname_sam::prepareSAMInput(&mut aligned, args, &args.values("input")[0], 2);
    let mut aligned_reads = aligned.iterator().map_err(reader_error)?.peekable();
    if header.getSortOrder() != SortOrder::queryname {
        return Err(exception(
            "java.lang.IllegalStateException",
            "aligned sam must be sorted by queryname",
        ));
    }
    let path = scalarGATKPath(args, "unmapped-sam").ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.unmappedSamFile" is null"#,
        )
    })?;
    let mut unmapped = open_reader(path, None, None, "SILENT", false)?;
    crate::queryname_sam::prepareSAMInput(&mut unmapped, args, path, 2);
    let mut unmapped_reads = unmapped.iterator().map_err(reader_error)?;
    let mut tool = TransferReadTags::onTraversalStart(
        header,
        aligned_reads.peek().is_some(),
        &mut unmapped_reads,
        args,
    )?;
    tool.traverse(&mut aligned_reads, &mut unmapped_reads)?;
    tool.onTraversalSuccess()
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    const NAME: &str = "TransferReadTags";
    crate::command_line_program_native::runCommandWithSetup(
        args,
        OPTIONS,
        crate::main_program::ToolUsage::from_pages(NAME).expect("embedded usage"),
        crate::gkl_bgzf::Level::Writer,
        Some((NAME, crate::tool_status::ToolStatus::Experimental)),
        |_| Ok(()),
        |parsed, ()| execute(parsed),
    )
}
