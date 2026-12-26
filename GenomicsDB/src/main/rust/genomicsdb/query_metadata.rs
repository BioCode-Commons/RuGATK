//! GenomicsDB 1.5.5 combined-gVCF header for a local GATK workspace.
//! The array reader checks the physical germline schema. The mapping files
//! supply the sample order and the global TileDB column of each contig.
use serde_json::Value;
use std::collections::HashSet;
use std::fs;
use std::io::{self, ErrorKind};
use std::path::Path;

#[derive(Debug)]
pub struct QueryMetadata {
    pub(crate) fields: super::vid_mapper::QueryFields,
    pub(crate) batch_ends: Vec<usize>,
    pub(crate) array_name: String,
    pub(crate) contig: String,
    pub(crate) workspace: std::path::PathBuf,
    /// Complete VCF text header including the newline after the sample names.
    pub header: String,
    pub samples: usize,
    /// TileDB column of the first base (VCF position 1).
    pub contig_offset: i64,
    pub contig_length: i32,
}

const PASS: &str = "##FILTER=<ID=PASS,Description=\"All filters passed\">";
const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message.into())
}

fn read_mapping(path: &Path) -> io::Result<Value> {
    let bytes = fs::read(path)?;
    serde_json::from_slice(&bytes).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

fn entries<'a>(map: &'a Value, key: &str) -> io::Result<&'a [Value]> {
    map[key]
        .as_array()
        .filter(|items| !items.is_empty())
        .map(Vec::as_slice)
        .ok_or_else(|| invalid(format!("Missing or empty GenomicsDB {key} array")))
}

// JsonFormat.printer() writes protobuf int64 values as decimal strings.
fn integer(entry: &Value, key: &str) -> io::Result<i64> {
    let value = &entry[key];
    value
        .as_i64()
        .or_else(|| value.as_str()?.parse().ok())
        .filter(|&n| n >= 0)
        .ok_or_else(|| invalid(format!("Invalid GenomicsDB {key}")))
}

fn name<'a>(entry: &'a Value, key: &str) -> io::Result<&'a str> {
    entry[key]
        .as_str()
        .filter(|s| !s.is_empty() && !s.contains(['\0', '\t', '\r', '\n']))
        .ok_or_else(|| invalid(format!("Invalid GenomicsDB {key}")))
}

/// VidMapper::parse_callset_protobuf and BroadCombinedGVCFOperator's
/// all-rows query. TileDB row order is authoritative even when the JSON
/// entries are out of order or the names differ from the original VCFs.
fn parse_callsets(mapping: &Value) -> io::Result<Vec<&str>> {
    let entries = entries(mapping, "callsets")?;
    let mut rows = vec![""; entries.len()];
    let mut names = HashSet::with_capacity(entries.len());
    for entry in entries {
        let sample = name(entry, "sample_name")?;
        let index = usize::try_from(integer(entry, "row_idx")?)
            .map_err(|_| invalid("GenomicsDB row index overflow"))?;
        let slot = rows.get_mut(index).ok_or_else(|| {
            invalid("Row indexes with missing sample/callset information found in callsets mapping")
        })?;
        if !slot.is_empty() {
            return Err(invalid(format!(
                "Sample/callset {sample} has the same row idx as {slot}"
            )));
        }
        if !names.insert(sample) {
            return Err(invalid(format!("Duplicate sample/callset name {sample}")));
        }
        *slot = sample;
    }
    Ok(rows)
}

/// VidMapper::parse_contigs_from_vidmap. Keep the input order when adding
/// missing contigs to the template. Offsets may contain gaps.
fn parse_contigs(
    mapping: &Value,
    requested: &str,
    present: &HashSet<&str>,
    header: &mut String,
) -> io::Result<(i64, i32)> {
    let mut names = HashSet::new();
    let mut previous_end = 0;
    let mut selected = None;
    for entry in entries(mapping, "contigs")? {
        let id = name(entry, "name")?;
        if !names.insert(id) {
            return Err(invalid(format!("Duplicate contigs found: {id}")));
        }
        let offset = integer(entry, "tiledb_column_offset")?;
        let length = integer(entry, "length")?;
        if offset < previous_end {
            return Err(invalid("Overlapping contigs found"));
        }
        previous_end = offset
            .checked_add(length)
            .ok_or_else(|| invalid("GenomicsDB column overflow"))?;
        if id == requested {
            let size = i32::try_from(length).map_err(|_| invalid("Contig length exceeds i32"))?;
            selected = Some((offset, size));
        }
        if !present.contains(id) {
            if id.contains([',', '<', '>']) {
                return Err(invalid(format!("Invalid VCF contig ID {id}")));
            }
            header.push_str(&format!("##contig=<ID={id},length={length}>\n"));
        }
    }
    selected.ok_or_else(|| {
        io::Error::new(
            ErrorKind::InvalidInput,
            format!("Unknown contig {requested}"),
        )
    })
}

/// The GATK writer supplies a sites-only template. HTSlib inserts PASS
/// immediately after fileformat and omits the internal trailing BCF IDX.
/// Leave descriptions, command lines and other metadata in input order.
fn read_template<'a>(template: &'a str, header: &mut String) -> io::Result<HashSet<&'a str>> {
    let mut lines = template.lines();
    let version = lines
        .next()
        .filter(|s| s.starts_with("##fileformat=VCFv"))
        .ok_or_else(|| invalid("Missing VCF fileformat in vcfheader.vcf"))?;
    header.push_str(version);
    header.push('\n');
    header.push_str(PASS);
    header.push('\n');
    let mut contigs = HashSet::new();
    for line in lines {
        // bcf_hdr_read_required_sample_line(..., 0) also accepts templates
        // without a column line. Samples come exclusively from the mapping.
        if line == COLUMNS || line.strip_prefix(COLUMNS) == Some("\tFORMAT") {
            break;
        }
        if !line.starts_with("##") || line.contains('\0') {
            return Err(invalid(
                "Expected a sites-only VCF template in vcfheader.vcf",
            ));
        }
        if line.starts_with("##FILTER=<ID=PASS,") || line == "##FILTER=<ID=PASS>" {
            continue;
        }
        if let Some(fields) = line.strip_prefix("##contig=<ID=") {
            let id = fields.split([',', '>']).next().unwrap_or_default();
            if id.is_empty() || !contigs.insert(id) {
                return Err(invalid(format!("Invalid or duplicate VCF contig {id}")));
            }
        }
        if let Some((record, idx)) = line.strip_suffix('>').and_then(|s| s.rsplit_once(",IDX=")) {
            if record.contains("=<") && idx.parse::<u32>().is_ok() {
                header.push_str(record);
                header.push_str(">\n");
                continue;
            }
        }
        header.push_str(line);
        header.push('\n');
    }
    Ok(contigs)
}

/// Read the three files emitted by GenomicsDBImport for a local, single
/// partition query over all samples. No source gVCFs are needed at query time.
pub(super) fn read_query_metadata(
    workspace: &Path,
    array_name: &str,
    contig: &str,
) -> io::Result<QueryMetadata> {
    let vid = read_mapping(&workspace.join("vidmap.json"))?;
    let fields = entries(&vid, "fields")?;
    for (key, expected) in [("GT", "PP"), ("AD", "R"), ("PL", "G")] {
        let f = fields
            .iter()
            .find(|f| f["name"] == key)
            .ok_or_else(|| invalid(format!("Missing VID field {key}")))?;
        if f["length"][0]["variable_length_descriptor"] != expected
            || f["disable_remap_missing_with_non_ref"]
                .as_bool()
                .unwrap_or(false)
        {
            return Err(io::Error::new(
                ErrorKind::Unsupported,
                format!("Unsupported VID mapping for {key}"),
            ));
        }
    }
    let mapping = read_mapping(&workspace.join("callset.json"))?;
    let rows = parse_callsets(&mapping)?;
    let template = fs::read_to_string(workspace.join("vcfheader.vcf"))?;
    let mut header = String::with_capacity(template.len() + PASS.len());
    let present = read_template(&template, &mut header)?;
    let (contig_offset, contig_length) = parse_contigs(&vid, contig, &present, &mut header)?;
    header.push_str(COLUMNS);
    header.push_str("\tFORMAT");
    for sample in &rows {
        header.push('\t');
        header.push_str(sample);
    }
    header.push('\n');
    Ok(QueryMetadata {
        fields: super::vid_mapper::QueryFields::parse(fields)?,
        batch_ends: check_row_range(&workspace.join(array_name), rows.len())?,
        array_name: array_name.to_owned(),
        contig: contig.to_owned(),
        workspace: workspace.to_owned(),
        header,
        samples: rows.len(),
        contig_offset,
        contig_length,
    })
}

/// The GATK interval-list export uses VID order and integer column
/// offsets even when a partition contains no variant records.
pub fn read_vid_contigs(vid_map: &Path) -> io::Result<Vec<(String, i64, i64)>> {
    let mapping = read_mapping(vid_map)?;
    entries(&mapping, "contigs")?
        .iter()
        .map(|entry| {
            Ok((
                name(entry, "name")?.to_owned(),
                integer(entry, "tiledb_column_offset")?,
                integer(entry, "length")?,
            ))
        })
        .collect()
}

/// VariantArrayInfo::get_array_column_bounds. The endpoints are inclusive.
pub fn get_array_column_bounds(dir: &Path) -> io::Result<(i64, i64)> {
    let map = read_mapping(&dir.join("genomicsdb_meta_dir/genomicsdb_column_bounds.json"))?;
    Ok((integer(&map, "min_column")?, integer(&map, "max_column")?))
}

/// Fragment-free arrays still carry the full import interval. TileDB
/// columns are zero-based offsets into the merged contig dictionary.
pub(super) fn check_column_bounds(
    dir: &Path,
    offset: i64,
    first: i64,
    last: i64,
) -> io::Result<()> {
    let (low, high) = get_array_column_bounds(dir)?;
    if offset.checked_add(first - 1) != Some(low)
        || offset.checked_add(last - 1) != Some(high)
    {
        return Err(invalid("GenomicsDB column bounds do not match partition"));
    }
    Ok(())
}

/// Every batch of a fresh import writes one cumulative row bound,
/// including batches without any cells. UUID order is immaterial.
fn check_row_range(dir: &Path, samples: usize) -> io::Result<Vec<usize>> {
    let mut ends = Vec::new();
    for file in fs::read_dir(dir.join("genomicsdb_meta_dir"))? {
        let file = file?;
        let name = file.file_name();
        let name = name.to_string_lossy();
        if !name.starts_with("genomicsdb_meta_") || !name.ends_with(".json") {
            continue;
        }
        let map = read_mapping(&file.path())?;
        if map.get("lb_row_idx").is_none() && map.get("max_valid_row_idx_in_array").is_none() {
            continue;
        }
        let last = integer(&map, "max_valid_row_idx_in_array")?;
        if integer(&map, "lb_row_idx")? != 0 || last >= samples as i64 || ends.len() >= samples {
            return Err(invalid(
                "GenomicsDB partition does not match callset row range",
            ));
        }
        ends.push(last as usize + 1);
    }
    ends.sort_unstable();
    if ends.last().copied() != Some(samples) || ends.windows(2).any(|pair| pair[0] == pair[1]) {
        return Err(invalid("Missing GenomicsDB row range"));
    }
    Ok(ends)
}
