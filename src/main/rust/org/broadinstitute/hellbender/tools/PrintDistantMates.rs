//! GATK 4.7.0.0 PrintDistantMates for local reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{
        createSAMWriter, exception, openAligned, reader_error, run_cli_with_setup, sam_error,
        writer_error,
    },
    read_walker_native::{
        filter_options::native::checkResolvedInstances, logFilterSummary, mapped,
        read_filter::ReadFilter, sam::{resolveReadFilters, ResolvedReadFilters},
        setReadTraversalBounds, Predicate,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMRecord, SAMTagValue, SamReadIterator, SamReader,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

pub const DISTANT_MATE_TAG: &str = "DM";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false),
    Spec::new("input", "I", false, true),
    Spec::new("read-index", "read-index", false, true),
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
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("read-filter", "RF", false, true),
    Spec::new("disable-read-filter", "DF", false, true),
    Spec::new("inverted-read-filter", "XRF", false, true),
    Spec::new("disable-tool-default-read-filters", "", true, false),
    Spec::new("mate-too-distant-length", "", false, false),
    Spec::new("minimum-mapping-quality", "", false, false),
    Spec::new("maximum-mapping-quality", "", false, false),
];

fn setPosition(read: &mut SAMRecord, name: Option<&str>, start: i32) -> HtsResult<()> {
    if name.is_none_or(|v| v == "*") || start < 1 {
        return Err(exception("java.lang.IllegalArgumentException",format!(
            "contig must be non-null and not equal to *, and start must be >= 1\nContig: {}\nStart: {start}",
            name.unwrap_or("null"))));
    }
    read.setReferenceName(name).map_err(sam_error)?;
    read.setAlignmentStart(start);
    read.setReadUnmappedFlag(false);
    Ok(())
}
fn setAttribute(read: &mut SAMRecord, key: &str, value: Option<SAMTagValue>) -> HtsResult<()> {
    read.setAttribute(key, value)
        .map_err(|e| exception(e.className(), e))
}
fn getNM(read: &SAMRecord) -> HtsResult<Option<i32>> {
    let mismatch = || {
        exception(
            "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch",
            "Attribute NM not of (or convertible to) type integer",
        )
    };
    let Some(nm) = read
        .getAttribute("NM")
        .map_err(|e| exception(e.className(), e))?
    else {
        return Ok(None);
    };
    Ok(Some(match nm {
        SAMTagValue::Integer(n) => *n,
        SAMTagValue::Short(n) => i32::from(*n),
        SAMTagValue::Byte(n) => i32::from(*n),
        SAMTagValue::Long(n) => i32::try_from(*n).map_err(|_| mismatch())?,
        SAMTagValue::String(n) => parseInt(&JStr::from(n.as_str())).map_err(|_| mismatch())?,
        SAMTagValue::Character(c) => {
            parseInt(&JStr::from(String::from_utf16_lossy(&[*c]).as_str()))
                .map_err(|_| mismatch())?
        }
        _ => return Err(mismatch()),
    }))
}
pub fn isDistantMate(read: &SAMRecord) -> HtsResult<bool> {
    read.hasAttribute(DISTANT_MATE_TAG)
        .map_err(|e| exception(e.className(), e))
}

pub fn doDistantMateAlterations(read: &SAMRecord) -> HtsResult<SAMRecord> {
    apply(read.clone())
}

// Traversal owns each SAMRecord. Consume it directly; the public method
// above must preserve the caller's input.
fn apply(mut read: SAMRecord) -> HtsResult<SAMRecord> {
    let nm = getNM(&read)?.map(|n| n.to_string()).unwrap_or_default();
    let (contig, start) = if mapped(&read) {
        (read.getReferenceName(), read.getAlignmentStart())
    } else {
        ("null", 0)
    };
    let strand = if read.getReadNegativeStrandFlag() {
        "-"
    } else {
        "+"
    };
    let cigar = read.getCigar().map_err(sam_error)?;
    let oa = format!(
        "{contig},{start},{strand},{cigar},{},{nm};",
        read.getMappingQuality()
    );
    setAttribute(&mut read, "NM", None)?;
    setAttribute(&mut read, "OA", Some(SAMTagValue::String(oa)))?;
    setAttribute(
        &mut read,
        DISTANT_MATE_TAG,
        Some(SAMTagValue::String(String::new())),
    )?;
    if !read.getReadPairedFlag() {
        return Err(exception(
            "java.lang.IllegalStateException",
            "Cannot get mate information for an unpaired read",
        ));
    }
    let placed = !read.getMateUnmappedFlag().map_err(sam_error)?
        && read.getMateReferenceName() != "*"
        && read.getMateAlignmentStart() != 0;
    let mate = placed.then(|| read.getMateReferenceName().to_owned());
    let start = if placed {
        read.getMateAlignmentStart()
    } else {
        0
    };
    setPosition(&mut read, mate.as_deref(), start)?;
    read.setCigarString("*");
    read.setMappingQuality(0);
    read.setReadUnmappedFlag(true);
    Ok(read)
}

pub fn undoDistantMateAlterations(read: &SAMRecord) -> HtsResult<SAMRecord> {
    let Some(oa) = read
        .getStringAttribute("OA")
        .map_err(|e| exception(e.className(), e))?
    else {
        return Ok(read.clone());
    };
    let mut copy = read.clone();
    setAttribute(&mut copy, DISTANT_MATE_TAG, None)?;
    setAttribute(&mut copy, "OA", None)?;
    let restore = || -> Option<SAMRecord> {
        let mut fields = oa.split(',');
        let contig = fields.next()?;
        let start = parseInt(&JStr::from(fields.next()?)).ok()?;
        setPosition(&mut copy, Some(contig), start).ok()?;
        copy.setReadNegativeStrandFlag(fields.next()? == "-");
        copy.setCigarString(fields.next()?);
        let mq = parseInt(&JStr::from(fields.next()?)).ok()?;
        if !(0..=255).contains(&mq) {
            return None;
        }
        copy.setMappingQuality(mq);
        let nm = fields.next()?;
        if nm.is_empty() {
            return None;
        }
        if nm.len() > 1 {
            let n = parseInt(&JStr::from(nm.get(..nm.len() - 1)?)).ok()?;
            setAttribute(&mut copy, "NM", Some(SAMTagValue::Integer(n))).ok()?;
        }
        Some(copy)
    };
    restore().ok_or_else(|| Failure(2, format!("can't recover alignment from OA tag: {oa}")))
}

fn getDefaultReadFilters(args: &ParsedArguments<'_>) -> HtsResult<ResolvedReadFilters> {
    const DEFAULT: &[&str] = &[
        "WellformedReadFilter",
        "PairedReadFilter",
        "PrimaryLineReadFilter",
        "NotDuplicateReadFilter",
        "MateDistantReadFilter",
    ];
    // This entry point has no tagged collection operands. An explicit null
    // clears a collection while an expanded file can contain a literal "null".
    if args.occurrences().any(|item| item == ("input", Some("null"))) {
        return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
    }
    let (resolved, ()) = resolveReadFilters(args, DEFAULT, 10, None, || {
        for name in ["output", "input"] {
            if args.get(name).is_none() {
                return Err(Failure(1, format!(
                    "Argument {name} was missing: Argument '{name}' is required"
                )));
            }
        }
        Ok(())
    })?;
    Ok(resolved)
}

fn traverse(
    reads: SamReadIterator<'_>,
    filter: &mut ReadFilter<'_, Predicate<'_>>,
    writer: &mut FactorySAMFileWriter<'_>,
    total: &mut u64,
) -> HtsResult<()> {
    for next in reads {
        let read = next.map_err(reader_error)?;
        *total += 1;
        if filter.test(&read)? {
            writer.addAlignment(apply(read)?).map_err(writer_error)?;
        }
    }
    Ok(())
}

fn execute(args: &ParsedArguments<'_>, resolved: ResolvedReadFilters) -> HtsResult<()> {
    let mut filters = resolved.predicates(args)?;
    let (mut reader, header) = openAligned(args)?;
    let shared = reader.getSharedFileHeader().ok_or("No BAM header")?;
    let dict = shared.getSequenceDictionary();
    let (regions, unmapped) = setReadTraversalBounds(args, dict)?;
    if (!regions.is_empty() || unmapped) && !reader.hasIndex() {
        let path = std::path::absolute(args.get("input").unwrap())
            .map_err(|e| Failure(2, e.to_string()))?;
        return Err(Failure(2,format!("Traversal by intervals was requested but some input files are not indexed.\nPlease index all input files:\n\nsamtools index {}\n",path.display())));
    }
    if regions.is_empty() && !unmapped {
        if let Some(input) = args.get("input") {
            crate::queryname_sam::prepareSAMInput(&mut reader, args, input, 1);
        }
    }
    // GATKTool.createSAMWriter dereferences an explicitly cleared GATKPath
    // here, after traversal bounds were checked. Never create a file named null.
    if args.get("output") == Some("null") {
        let method = if args.get("reference").is_some() { "toPath" } else { "isCram" };
        return Err(Failure(3, format!(
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.{method}()\" because \"outputPathSpecifier\" is null"
        )));
    }
    let mut writer = createSAMWriter("PrintDistantMates", false, header, args)?;
    let result = (|| -> HtsResult<()> {
        checkResolvedInstances(args)?;
        let mut filter = ReadFilter::fromList(&mut filters, dict)?;
        let mut total = 0;
        if !regions.is_empty() {
            traverse(
                reader.query(&regions, false).map_err(reader_error)?,
                &mut filter,
                &mut writer,
                &mut total,
            )?;
        } else if !unmapped {
            traverse(
                reader.iterator().map_err(reader_error)?,
                &mut filter,
                &mut writer,
                &mut total,
            )?;
        }
        if unmapped {
            traverse(
                reader.queryUnmapped().map_err(reader_error)?,
                &mut filter,
                &mut writer,
                &mut total,
            )?;
        }
        if matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG") {
            logFilterSummary(&filters, total);
        }
        Ok(())
    })();
    writer.close().map_err(writer_error)?;
    result?;
    reader.close().map_err(reader_error)
}
pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_setup(
        args, OPTIONS, crate::gkl_bgzf::Level::Writer,
        getDefaultReadFilters, |parsed, _, resolved| execute(parsed, resolved),
    )
}
