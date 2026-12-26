//! Default GATK 4.7.0.0 import command-line metadata.
//! The HTSJDK header writer handles quoting and ordering among older records.
use super::{input_error, Failure, HtsResult, JointArguments};
use crate::joint_arguments::ImportOptions;
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFHeaderFields, VCFHeaderLine, VCFMetadataLine, VCFSimpleHeaderLine,
};

// CommandLineProgram.getCommandLine emits explicit arguments in declaration
// order, followed by non-null defaults. GenomicsDBImport overrides both
// prefetch buffer defaults to zero before GATKTool initialization.
const DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("genomicsdb-workspace-path", None),
    ("genomicsdb-segment-size", Some("1048576")),
    ("variant", None),
    ("genomicsdb-vcf-buffer-size", Some("16384")),
    ("overwrite-existing-genomicsdb-workspace", Some("false")),
    ("batch-size", Some("0")),
    ("consolidate", Some("false")),
    ("sample-name-map", None),
    ("validate-sample-name-map", Some("false")),
    ("merge-input-intervals", Some("false")),
    ("reader-threads", Some("1")),
    ("max-num-intervals-to-import-in-parallel", Some("1")),
    ("merge-contigs-into-num-partitions", Some("0")),
    ("genomicsdb-shared-posixfs-optimizations", Some("false")),
    ("header", None),
    ("bypass-feature-reader", Some("false")),
    ("avoid-nio", Some("false")),
    ("genomicsdb-use-gcs-hdfs-connector", Some("false")),
    ("intervals", None),
    ("exclude-intervals", None),
    ("interval-set-rule", Some("UNION")),
    ("interval-padding", Some("0")),
    ("interval-exclusion-padding", Some("0")),
    ("interval-merging-rule", Some("ALL")),
    ("input", None),
    ("read-validation-stringency", Some("SILENT")),
    ("reference", None),
    ("sequence-dictionary", None),
    ("seconds-between-progress-updates", Some("10.0")),
    ("disable-sequence-dictionary-validation", Some("false")),
    ("create-output-bam-index", Some("true")),
    ("create-output-bam-md5", Some("false")),
    ("output-cram-version", Some("3.1")),
    ("create-output-variant-index", Some("true")),
    ("create-output-variant-md5", Some("false")),
    ("max-variants-per-shard", Some("0")),
    ("lenient", Some("false")),
    ("add-output-sam-program-record", Some("true")),
    ("add-output-vcf-command-line", Some("true")),
    ("cloud-prefetch-buffer", Some("0")),
    ("cloud-index-prefetch-buffer", Some("0")),
    ("disable-bam-index-caching", Some("false")),
    ("sites-only-vcf-output", Some("false")),
    ("tmp-dir", None),
    ("help", Some("false")),
    ("version", Some("false")),
    ("arguments_file", None),
    ("showHidden", Some("false")),
    ("verbosity", Some("INFO")),
    ("QUIET", Some("false")),
    ("use-jdk-deflater", Some("false")),
    ("use-jdk-inflater", Some("false")),
    ("gcs-max-retries", Some("20")),
    ("gcs-project-for-requester-pays", Some("")),
    ("disable-tool-default-read-filters", Some("false")),
];

fn get_command_line(args: &JointArguments, options: &ImportOptions) -> String {
    let mut command = args.tool.to_owned();
    let mut defaults = String::new();
    for &(name, default) in DECLARATIONS {
        if args.has(name) {
            // ArgumentDisplay keeps the original collection filename in
            // provenance even when Barclay has expanded it for traversal.
            if matches!(name, "variant" | "input")
                && args.occurrences().any(|(key, v)| {
                    key == name && v.is_some_and(|s| s.ends_with(".list") || s.ends_with(".args"))
                })
            {
                for (_, value) in args.occurrences().filter(|(key, _)| *key == name) {
                    command.push_str(" --");
                    command.push_str(name);
                    command.push(' ');
                    command.push_str(value.unwrap_or_default());
                }
                continue;
            }
            for (i, value) in args.values(name).iter().enumerate() {
                command.push_str(" --");
                command.push_str(name);
                if let Some(Some(tag)) = args.tags(name).get(i) {
                    command.push(':');
                    command.push_str(tag);
                }
                command.push(' ');
                match name {
                    "interval-padding" => command.push_str(&args.interval_padding.to_string()),
                    "interval-exclusion-padding" => {
                        command.push_str(&args.interval_exclusion_padding.to_string())
                    }
                    "genomicsdb-vcf-buffer-size" => {
                        command.push_str(&options.vcf_buffer_size.to_string())
                    }
                    "genomicsdb-segment-size" => {
                        command.push_str(&options.segment_size.to_string())
                    }
                    "batch-size" => command.push_str(&options.batch_size.to_string()),
                    "reader-threads" => command.push_str(&options.reader_threads.to_string()),
                    "max-num-intervals-to-import-in-parallel" => {
                        command.push_str(&options.max_intervals_in_parallel.to_string())
                    }
                    _ => command.push_str(value),
                }
                // Barclay appends the tag to both the option and its value.
                if let Some(Some(tag)) = args.tags(name).get(i) {
                    command.push(':');
                    command.push_str(tag);
                }
            }
        } else if let Some(value) = default {
            defaults.push_str(" --");
            defaults.push_str(name);
            defaults.push(' ');
            defaults.push_str(value);
        }
    }
    command.push_str(&defaults);
    command
}

// Utils.getDateTimeForDisplay uses JDK FormatStyle.LONG with the GATK
// US locale. RuPicard's java.util.Date supplies the system timezone,
// daylight saving adjustment and JDK English short zone name.
fn get_date_time_for_display() -> HtsResult<String> {
    const MONTHS: [&str; 12] = [
        "January",
        "February",
        "March",
        "April",
        "May",
        "June",
        "July",
        "August",
        "September",
        "October",
        "November",
        "December",
    ];
    let date = rupicard_jdk::java::util::date::now_string();
    let parts: Vec<_> = date.split_ascii_whitespace().collect();
    let bad = || Failure(3, "Invalid JDK system date".into());
    let [_, month, day, clock, zone, year] = parts.as_slice() else {
        return Err(bad());
    };
    let month = MONTHS
        .iter()
        .find(|m| m.starts_with(*month))
        .ok_or_else(bad)?;
    let day = day.trim_start_matches('0');
    let (hour, minutes) = clock.split_once(':').ok_or_else(bad)?;
    let hour = hour.parse::<u8>().map_err(|_| bad())?;
    let period = if hour < 12 { "AM" } else { "PM" };
    Ok(format!(
        "{month} {day}, {year} at {}:{minutes} {period} {zone}",
        (hour + 11) % 12 + 1
    ))
}

pub(super) fn get_default_tool_vcf_header_lines(
    args: &JointArguments,
    options: &ImportOptions,
) -> HtsResult<Vec<VCFMetadataLine>> {
    if !args.add_output_vcf_command_line {
        return Ok(vec![]);
    }
    tool_header_lines(args, get_command_line(args, options))
}

pub(crate) fn tool_header_lines(
    args: &JointArguments,
    command: String,
) -> HtsResult<Vec<VCFMetadataLine>> {
    let mut fields = VCFHeaderFields::new();
    // The order is the iteration order of the four-entry JDK HashMap
    // passed to VCFSimpleHeaderLine by GATKVariantContextUtils.
    fields.insert("ID", args.tool);
    fields.insert("CommandLine", command);
    fields.insert("Version", "4.7.0.0");
    fields.insert("Date", get_date_time_for_display()?);
    Ok(vec![
        VCFHeaderLine::new("source", args.tool)
            .map_err(input_error)?
            .into(),
        VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
            .map_err(input_error)?
            .into(),
    ])
}
