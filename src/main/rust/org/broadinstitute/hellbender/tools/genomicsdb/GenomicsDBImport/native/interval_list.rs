//! GenomicsDBImport's read-only --output-interval-list-to-file mode.
#![allow(non_snake_case)]

use super::{initialize_mappings, input_error, unsupported, Source};
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native, genomicsdb_constants as names,
    joint_arguments::JointArguments,
    simple_interval::SimpleInterval,
};
use rugatk_genomicsdb::genomicsdb::query_metadata::{get_array_column_bounds, read_vid_contigs};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{IOUtil, Interval, IntervalList},
        SAMSequenceDictionary, SAMSequenceRecord,
    },
    variant::vcf::VCFFileReader,
};
use std::{fs, path::Path};

fn error(reason: impl ToString) -> Failure {
    Failure(3, reason.to_string())
}

fn initializeHeaderAndSampleMappings(
    workspace: &Path,
    inputs: Source<'_>,
    bypass: bool,
) -> HtsResult<SAMSequenceDictionary> {
    // The original tool gives an explicit -V or sample name map precedence
    // over vcfheader.vcf, even when not importing any new records.
    if !matches!(&inputs, Source::Variants(paths) if paths.is_empty()) {
        let metadata = initialize_mappings(inputs, bypass, Vec::new()).map_err(input_error)?;
        let mut dictionary = SAMSequenceDictionary::new();
        for (name, length) in metadata.dictionary {
            dictionary.addSequence(SAMSequenceRecord::new(&name, length).map_err(input_error)?)
                .map_err(input_error)?;
        }
        return Ok(dictionary);
    }
    let file = workspace.join(names::DEFAULT_VCFHEADER_FILE_NAME);
    if !file.is_file() {
        let spec = HtsPath::new(&file.to_string_lossy()).map_err(input_error)?;
        let reason = if file.is_dir() { "It is a directory." } else { "It doesn't exist." };
        return Err(input_error(format!(
            "Couldn't read file {}. Error was: {reason}", spec.getURIString()
        )));
    }
    VCFFileReader::getSequenceDictionary(&file)
        .map_err(input_error)?
        .ok_or_else(|| input_error("The merged vcf header has no sequence dictionary. Please provide a header that contains a sequence dictionary."))
}

fn listGenomicsDBArrays(workspace: &Path) -> HtsResult<Vec<String>> {
    // TileDBUtils::get_array_names returns local directory enumeration
    // order. The FeatureReader's chromosome sort is not used for export.
    let mut names = Vec::new();
    for entry in fs::read_dir(workspace).map_err(input_error)? {
        let entry = entry.map_err(input_error)?;
        if entry.path().join("__array_schema.tdb").is_file() {
            names.push(entry.file_name().into_string().map_err(|_| unsupported("non-UTF-8 array name"))?);
        }
    }
    Ok(names)
}

fn generateIntervalListFromWorkspace(arrays: &[String]) -> HtsResult<Vec<SimpleInterval>> {
    let mut result = Vec::new();
    for name in arrays {
        let mut parts = name.trim_end_matches('$').split('$');
        let (Some(contig), Some(start), Some(end), None) =
            (parts.next(), parts.next(), parts.next(), parts.next())
        else {
            continue;
        };
        let integer = |s: &str| s.parse::<i32>().map_err(|_| {
            error(format!("java.lang.NumberFormatException: For input string: \"{s}\""))
        });
        result.push(SimpleInterval::new(Some(contig), integer(start)?, integer(end)?).map_err(error)?);
    }
    Ok(result)
}

fn generateIntervalListFromVidMap(
    workspace: &Path,
    arrays: &[String],
) -> HtsResult<Vec<SimpleInterval>> {
    let vid = workspace.join(names::DEFAULT_VIDMAP_FILE_NAME);
    let contigs = read_vid_contigs(&vid).map_err(|_| input_error(format!(
        "Could not get vid map protobuf from file:{}. Is the workspace corrupted?", vid.display()
    )))?;
    let mut result = Vec::new();
    for name in arrays {
        let (min, max) = get_array_column_bounds(&workspace.join(name)).map_err(input_error)?;
        // Coalesced partitions contain whole contigs. Test only the first
        // column, in VID order, using inclusive zero-based bounds.
        for (contig, offset, length) in &contigs {
            if (min..=max).contains(offset) {
                let end = i32::try_from(*length)
                    .map_err(|_| error("java.lang.ArithmeticException: integer overflow"))?;
                result.push(SimpleInterval::new(Some(contig), 1, end).map_err(error)?);
            }
        }
    }
    Ok(result)
}

// IntervalListWriter uses an ordinary java.util.zip stream with HTSJDK's
// configured compression level. This is not BGZF, even in a GKL build.
#[cfg(feature = "gkl-bgzf")]
fn writeCompressedIntervalList(list: &IntervalList, path: &Path) -> HtsResult<()> {
    use ruhtsjdk::htsjdk::samtools::SAMTextHeaderCodec;
    use rupicard_zlib::gzip::GzipWriter;
    use std::io::{self, BufWriter, Write};

    let file = fs::File::create(path).map_err(|_| {
        let uri = HtsPath::new(&path.to_string_lossy())
            .map(|p| p.getURI().to_owned())
            .unwrap_or_else(|_| path.display().to_string());
        error(format!("htsjdk.samtools.SAMException: Error opening file for writing: {uri}"))
    })?;
    let write = || -> io::Result<()> {
        let gzip = GzipWriter::new(file, crate::gkl_bgzf::SAMJDK_COMPRESSION_LEVEL)?;
        let mut out = BufWriter::with_capacity(128 * 1024, gzip);
        SAMTextHeaderCodec::new().encode(&mut out, list.getHeader())?;
        for item in list {
            writeln!(
                out, "{}\t{}\t{}\t{}\t{}",
                item.getContig().unwrap_or_default(), item.getStart(), item.getEnd(),
                item.getStrand().encode(), item.getName().unwrap_or(".")
            )?;
        }
        out.flush()?;
        out.get_mut().finish()
    };
    write().map_err(|_| error(format!(
        "htsjdk.samtools.util.RuntimeIOException: Error writing out interval list to file: {}",
        path.display()
    )))
}

fn writeIntervalListToFile(
    dictionary: SAMSequenceDictionary,
    intervals: &[SimpleInterval],
    path: &Path,
) -> HtsResult<()> {
    let mut list = IntervalList::withDictionary(dictionary);
    for i in intervals {
        list.add(Interval::new(i.getContig(), i.getStart(), i.getEnd()))
            .map_err(|e| error(format!("java.lang.IllegalArgumentException: {e}")))?;
    }
    if IOUtil::hasGzipFileExtension(path) {
        #[cfg(feature = "gkl-bgzf")]
        return writeCompressedIntervalList(&list, path);
        #[cfg(not(feature = "gkl-bgzf"))]
        return Err(unsupported("gzip interval-list output without the launcher codec"));
    }
    list.write(path).map_err(|e| error(format!("htsjdk.samtools.SAMException: {e}")))
}

pub(super) fn run(
    args: &JointArguments,
    workspace: &Path,
    inputs: Source<'_>,
    bypass: bool,
) -> HtsResult<()> {
    let output = args.get("output-interval-list-to-file")
        .ok_or_else(|| input_error("Missing interval list output"))?;
    let path = HtsPath::new(output).map_err(input_error)?;
    let path = path.toPath().map_err(|_| unsupported("remote interval list output"))?;
    let dictionary = initializeHeaderAndSampleMappings(workspace, inputs, bypass)?;
    let arrays = listGenomicsDBArrays(workspace)?;
    let mut intervals = generateIntervalListFromWorkspace(&arrays)?;
    let inputs = gatk_tool_native::open_input_headers(args)?;
    if args.has("intervals") || args.has("exclude-intervals") {
        // GATKTool validates the command-line intervals during onStartup.
        // GenomicsDBImport still exports the original workspace intervals.
        if args.verbosity != "ERROR" {
            eprintln!("genomicsdb-update-workspace-path was set, so ignoring specified intervals.The tool will use the intervals specified by the initial import");
        }
        args.traversal_intervals(&dictionary, false)?;
    }
    let sequences = gatk_tool_native::sequences(&dictionary)?;
    inputs.validate_sequence_dictionaries(Some(&sequences), &[])?;
    if !workspace.join("__tiledb_workspace.tdb").is_file() {
        return Err(input_error(format!("Error creating GenomicsDB workspace: {}", workspace.display())));
    }
    if intervals.is_empty() {
        intervals = generateIntervalListFromVidMap(workspace, &arrays)?;
    }
    writeIntervalListToFile(dictionary, &intervals, path)?;
    println!("Tool returned:\ntrue");
    Ok(())
}
