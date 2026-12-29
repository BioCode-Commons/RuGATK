//! Native local metadata for new workspaces (GenomicsDB 1.5.5).
//! A complete header and the interval list are checked before any output is created.
use crate::sample_name_map::SampleNameMap;
use rugatk_genomicsdb::loader::vcf2tiledb::PartitionDictionary;
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::writer::VCFWriter,
    vcf::{VCFFileReader, VCFHeader, VCFMetadataLine, VCFReader, VCFUtils},
};
use std::{
    borrow::Cow,
    collections::HashMap,
    fs::{File, OpenOptions},
    io::{self, Write},
    path::Path,
};

#[path = "vid_map.rs"]
mod vid_map;

pub enum Source<'a> {
    Variants(&'a [String]),
    SampleNameMap {
        path: &'a Path,
        header: Option<&'a str>,
    },
}

pub struct HeaderMappings {
    pub dictionary: Vec<(String, i32)>,
    samples: Vec<(String, String)>,
    indices: HashMap<String, String>,
    header: String,
    vid_map: String,
    standard_layout: bool,
}

pub struct ImportFiles<'a> {
    pub workspace: &'a Path,
    /// Dictionary order, 1-based inclusive. Intervals have already been merged.
    pub intervals: &'a [(String, i32, i32)],
    pub batch_size: i32,
    pub max_intervals_in_parallel: i32,
    pub buffer_size: i64,
    pub segment_size: i64,
    pub consolidate: bool,
    pub shared_posix: bool,
}

fn invalid(error: impl ToString) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, error.to_string())
}

fn read_header(path: &str, feature_input: bool) -> io::Result<VCFHeader> {
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    let mut reader = VCFFileReader::withRequirement(path, false)?;
    // --header is also registered as a FeatureInput. A block-compressed
    // header must be queryable even when dictionary checks are disabled.
    if feature_input && IOUtil::hasBlockCompressedExtension(path) && !reader.isQueryable()? {
        reader.close()?;
        let name = std::path::absolute(path)?;
        return Err(invalid(format!("An index is required but was not found for file {}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.",name.display())));
    }
    let header = reader.getFileHeader().clone();
    reader.close()?;
    Ok(header)
}

fn check_index<'a>(
    raw: &'a str, index: Option<&str>, bypass_feature_reader: bool, from_map: bool,
) -> io::Result<Cow<'a, str>> {
    let local = crate::io_utils::getLocalPath(raw)?;
    let path = local.as_ref();
    // Map fields have already passed URI syntax checks. A scheme-less
    // filename is literal, including non-ASCII text and percent triplets.
    if !from_map && matches!(&local, Cow::Borrowed(_)) && (!path.is_ascii()
        || path.contains([':', '?', '#'])
        || path.bytes().any(|c| c <= b' ' || c == b'%'))
    {
        return Err(invalid(
            "Native file import requires a local path without URI escapes",
        ));
    }
    // Only bypass validates the tabix index before creating a workspace.
    // The normal reader resolves its own Tribble or tabix index on open.
    if !bypass_feature_reader {
        if path.to_ascii_lowercase().ends_with(".bcf") {
            return Err(invalid("Native GenomicsDBImport expects VCF input"));
        }
        return Ok(local);
    }
    if !path.to_ascii_lowercase().ends_with(".vcf.gz") {
        return Err(invalid(format!("Input variant files must be block compressed vcfs when using bypass-feature-reader, but {path} does not end with the standard file extension .vcf.gz")));
    }
    let index_path = match index {
        Some(name) => crate::io_utils::getLocalPath(name)?,
        None => Cow::Owned(format!("{path}.tbi")),
    };
    let name = index_path.as_ref();
    let file = File::open(name).map_err(|error| {
        if error.kind() == io::ErrorKind::NotFound {
            use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
            let uri = HtsPath::new(name).map(|p| p.getURI().to_owned())
                .unwrap_or_else(|_| name.to_owned());
            invalid(format!("Couldn't read file {uri}. Error was: It doesn't exist."))
        } else {
            error
        }
    })?;
    if !file.metadata()?.is_file() {
        return Err(invalid(format!("Index path {name} is not a regular file")));
    }
    Ok(local)
}

/// GenomicsDBImport.initializeHeaderAndSampleMappings. The -V path merges
/// headers in argument order. A sample map takes its first header in Java
/// TreeMap order, even if the input lines are deliberately unsorted.
pub fn initialize_header_and_sample_mappings(source: Source<'_>) -> io::Result<HeaderMappings> {
    initialize_mappings(source, true, Vec::new()).map(|(mappings, _)| mappings)
}

struct MergedInputs {
    samples: Vec<(String, String)>,
    indices: HashMap<String, String>,
    lines: Vec<VCFMetadataLine>,
    dictionary: SAMSequenceDictionary,
}

fn merge_inputs(
    source: Source<'_>,
    bypass_feature_reader: bool,
    defaults: Vec<VCFMetadataLine>,
) -> io::Result<MergedInputs> {
    let mut headers = Vec::new();
    // SampleNameMap reports duplicate inputs with their original spelling.
    // Keep decoded URI paths separately only until those checks are done.
    let mut local_vcfs = HashMap::new();
    let defer_paths = !bypass_feature_reader && matches!(&source, Source::SampleNameMap { .. });
    let (names, override_header) = match source {
        Source::Variants(files) => {
            let mut names = SampleNameMap::new();
            headers.reserve(files.len());
            for path in files {
                let local = check_index(path, None, bypass_feature_reader, false)?;
                let header = read_header(&local, false)?;
                super::assertGVCFHasOnlyOneSample(
                    path, header.getNGenotypeSamples(),
                ).map_err(invalid)?;
                let samples = header.getGenotypeSamples();
                names.addSample(&samples[0], path)?;
                if let Cow::Owned(local) = local {
                    local_vcfs.insert(samples[0].to_owned(), local);
                }
                headers.push(header);
            }
            (names, None)
        }
        Source::SampleNameMap { path, header } => {
            let names = SampleNameMap::loadWithSample(path, |sample, file, index| {
                // The ordinary reader parses all rows before resolving
                // filenames. Only bypass checks the index on each row.
                if defer_paths {
                    return Ok(());
                }
                if let Cow::Owned(local) = check_index(file, index, true, true)? {
                    local_vcfs.insert(sample.to_owned(), local);
                }
                Ok(())
            })?;
            (names, header)
        }
    };
    let (mut samples, indices) = names.intoSortedPaths();
    if defer_paths {
        for (_, path) in &mut samples {
            if let Cow::Owned(local) = check_index(path, None, false, true)? {
                *path = local;
            }
        }
    } else if !local_vcfs.is_empty() {
        for (sample, path) in &mut samples {
            if let Some(local) = local_vcfs.remove(sample.as_str()) {
                *path = local;
            }
        }
    }
    let first=samples.first().ok_or_else(||invalid("Bad input: At least 1 sample is required but none were found in the sample mapping file"))?;
    let mut lines = if headers.is_empty() {
        read_header(
            override_header.unwrap_or(&first.1),
            override_header.is_some(),
        )?
        .getMetaDataInInputOrder()
    } else {
        VCFUtils::smartMergeHeaders(&mut headers, true).map_err(invalid)?
    };
    lines.extend(defaults);
    // Preserve complete SAM records, including the VCF assembly attribute.
    // The VID format uses only their names and lengths.
    let mut dictionary = SAMSequenceDictionary::new();
    for line in &lines {
        if let VCFMetadataLine::Contig(contig) = line {
            dictionary.addSequence(contig.getSAMSequenceRecord().map_err(invalid)?)
                .map_err(invalid)?;
        }
    }
    if dictionary.isEmpty() {
        return Err(invalid("The merged vcf header has no sequence dictionary. Please provide a header that contains a sequence dictionary."));
    }
    if bypass_feature_reader && !indices.is_empty() {
        return Err(invalid("Indices were specified for some VCFs in the sample name map file, but --bypass-feature-reader was also specified. Specifying explicit indices is not supported when running with --bypass-feature-reader"));
    }
    Ok(MergedInputs { samples, indices, lines, dictionary })
}

pub(crate) fn input_dictionary(
    source: Source<'_>, bypass_feature_reader: bool,
) -> io::Result<SAMSequenceDictionary> {
    // Interval-list export never starts the VID mapper or workspace writer.
    Ok(merge_inputs(source, bypass_feature_reader, Vec::new())?.dictionary)
}

pub(crate) fn initialize_mappings(
    source: Source<'_>,
    bypass_feature_reader: bool,
    defaults: Vec<VCFMetadataLine>,
) -> io::Result<(HeaderMappings, SAMSequenceDictionary)> {
    let MergedInputs { samples, mut indices, lines, dictionary: merged_dictionary } =
        merge_inputs(source, bypass_feature_reader, defaults)?;
    let dictionary = merged_dictionary.getSequences().iter().map(|record| {
        let name = record.getSequenceName().ok_or_else(|| invalid("Missing sequence name"))?;
        Ok((name.to_owned(), record.getSequenceLength()))
    }).collect::<io::Result<Vec<_>>>()?;
    let (vid_map, standard_layout) =
        vid_map::generate_vid_map_from_merged_header(&lines, &dictionary)?;
    if !indices.is_empty() {
        for (sample, _) in &samples {
            if let Some(index) = indices.get_mut(sample) {
                if let Cow::Owned(local) = crate::io_utils::getLocalPath(index)? {
                    *index = local;
                }
            }
        }
    }
    let mut header = String::new();
    let merged = VCFHeader::fromMetaData(lines);
    VCFWriter::writeHeaderTo(
        &merged,
        &mut header,
        VCFWriter::getVersionLine(),
        "vcfheader.vcf",
    )?;
    // Java's VCF writer encodes the header as ISO-8859-1 and later decodes
    // its buffer using the default charset. Do not silently assume UTF-8.
    if !header.is_ascii() || samples.iter().any(|(s, _)| !s.is_ascii()) {
        return Err(invalid(
            "Non-ASCII GenomicsDB metadata requires the original header writer",
        ));
    }
    Ok((HeaderMappings {
        dictionary,
        samples,
        indices,
        header,
        vid_map,
        standard_layout,
    }, merged_dictionary))
}

// JsonFormat.printer().preservingProtoFieldNames() quotes int64 values.
// Field order, repeated-field spacing and absence of a final newline matter.
fn quoted(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    push_quoted(&mut out, text, "");
    out
}

fn push_quoted(out: &mut String, text: &str, suffix: &str) {
    use std::fmt::Write;
    out.push('"');
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\x08' => out.push_str("\\b"),
            '\x0c' => out.push_str("\\f"),
            c if c < ' ' || c == '\u{2028}' || c == '\u{2029}' => {
                write!(out, "\\u{:04x}", c as u32).unwrap()
            }
            c => out.push(c),
        }
    }
    // Only the importer's fixed ASCII suffix is appended without escaping.
    out.push_str(suffix);
    out.push('"');
}

fn callset_map(samples: &[(String, String)], streams: bool) -> String {
    use std::fmt::Write;
    let mut json = String::from("{\n  \"callsets\": [");
    for (row, (sample, path)) in samples.iter().enumerate() {
        if row > 0 {
            json.push_str(", ")
        }
        json.push_str("{\n    \"sample_name\": ");
        push_quoted(&mut json, sample, "");
        write!(json, ",\n    \"row_idx\": \"{row}\",\n    \"idx_in_file\": \"0\",\n    \"stream_name\": ").unwrap();
        if streams {
            push_quoted(&mut json, sample, "_stream");
        } else {
            push_quoted(&mut json, path, "");
        }
        json.push_str("\n  }");
    }
    json.push_str("]\n}");
    json
}

fn write_new(path: &Path, contents: &str) -> io::Result<()> {
    let mut f = OpenOptions::new().write(true).create_new(true).open(path)?;
    f.write_all(contents.as_bytes())?;
    f.flush()
}

pub(crate) fn create_workspace(path: &Path) -> io::Result<()> {
    rugatk_genomicsdb::genomicsdb::array_metadata::create_workspace(path).map_err(|e| {
        if e.kind() == io::ErrorKind::AlreadyExists {
            // Storage distinguishes a workspace, a plain directory
            // and an existing file before returning this error.
            e
        } else {
            invalid(format!("Error creating GenomicsDB workspace: {}", path.display()))
        }
    })
}

impl HeaderMappings {
    /// Do not fall back after workspace creation. As in postImportFileCleanup,
    /// callset.json is published only after every batch has completed.
    pub fn import_files(
        &self,
        input: &ImportFiles<'_>,
        on_batch: impl FnMut(i32, i32) -> io::Result<()>,
    ) -> io::Result<()> {
        self.import_with_mode(input, None, on_batch)
    }

    pub(crate) fn import_with_mode(
        &self,
        input: &ImportFiles<'_>,
        feature_reader: Option<(&Path, i32)>,
        on_batch: impl FnMut(i32, i32) -> io::Result<()>,
    ) -> io::Result<()> {
        let n = i32::try_from(self.samples.len()).map_err(invalid)?;
        if feature_reader.is_none() && !self.indices.is_empty() {
            return Err(invalid("Explicit indices require FeatureReader input"));
        }
        if input.intervals.is_empty()
            || input.buffer_size <= 0
            || input.segment_size <= 0
            || input.batch_size < 0
            || input.max_intervals_in_parallel <= 0
        {
            return Err(invalid("Invalid GenomicsDB import dimensions"));
        }
        let dictionary = PartitionDictionary::for_intervals(&self.dictionary, input.intervals);
        let mut previous = None;
        for (contig, start, end) in input.intervals {
            let (idx, length) = dictionary
                .rank_and_length(contig)
                .ok_or_else(|| invalid(format!("Unknown contig {contig}")))?;
            if *start < 1
                || start > end
                || *end > length
                || contig.contains(['$', '/', '\0'])
                || previous.is_some_and(|p| p >= (idx, *start))
            {
                return Err(invalid(
                    "Expected ordered, disjoint 1-based GenomicsDB intervals",
                ));
            }
            previous = Some((idx, *end));
        }
        if input.workspace.as_os_str().is_empty() || input.workspace.to_string_lossy().contains(':')
        {
            return Err(invalid(
                "Native GenomicsDB import requires a local workspace path",
            ));
        }
        let ws = std::path::absolute(input.workspace)?;
        ws.to_str()
            .ok_or_else(|| invalid("Non-UTF8 workspace path"))?;
        let vid_path = ws.join("vidmap.json");
        let batch_size = if input.batch_size == 0 {
            n
        } else {
            input.batch_size.min(n)
        };
        let capacity = input
            .buffer_size
            .checked_mul(i64::from(batch_size))
            .and_then(|n| usize::try_from(n).ok())
            .ok_or_else(|| invalid("Invalid GenomicsDB buffer size"))?;
        let streams = feature_reader.map(|(_, reader_threads)| super::streams::Inputs {
            reader_threads,
            samples: &self.samples,
            indices: &self.indices,
            intervals: input.intervals,
            partition_capacity: capacity,
        });
        // Workspace creation uses the absolute path, but the partition path
        // is the spelling from the CLI. TileDB stores it in __array_schema.tdb.
        {
            let reader = streams
                .as_ref()
                .ok_or_else(|| invalid("Rust storage requires FeatureReader input"))?;
            if input.consolidate || input.shared_posix || !input.workspace.is_absolute() {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "Rust storage requires a new absolute local workspace without consolidation",
                ));
            }
            let plan = super::Plan::new_with_dictionary(
                input.workspace,
                &dictionary,
                &input.intervals[0],
                self.samples.len(),
            )?;
            // Resolve the extended layout and reject unsupported fields
            // before creating any workspace entries.
            let plan = if self.standard_layout {
                plan
            } else {
                plan.with_vid_map(&self.vid_map)?
            };
            create_workspace(&ws)?;
            write_new(&vid_path, &self.vid_map)?;
            write_new(&ws.join("vcfheader.vcf"), &self.header)?;
            reader.iterateOverSamplesInBatches(
                &plan,
                &dictionary,
                input.max_intervals_in_parallel,
                batch_size,
                on_batch,
            )?;
        }
        // Do not keep the entire callset JSON live alongside every batch.
        write_new(&ws.join("callset.json"), &callset_map(&self.samples, streams.is_some()))
    }
}
