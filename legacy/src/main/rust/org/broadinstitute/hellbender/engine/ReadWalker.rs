//! Traverse local alignments decoded by HTSJDK.

use std::fs;

#[path = "../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.rs"]
pub(crate) mod filter_options;
#[path = "filters/FragmentLengthReadFilter.rs"]
pub(crate) mod fragment_length_filter;
#[path = "filters/MappingQualityReadFilter.rs"]
pub(crate) mod mapping_quality_filter;
#[path = "filters/ReadLengthReadFilter.rs"]
pub(crate) mod read_length_filter;
#[path = "ReadsPathDataSource.rs"]
pub(crate) mod source;
use crate::{
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};
use source::{Dictionary, Header};

#[derive(Default)]
struct Options<'a> {
    inputs: Vec<&'a str>,
    output: Option<&'a str>,
    reference: Option<&'a str>,
    disable_all: bool,
    disable_wellformed: bool,
    filters: Vec<filter_options::Filter>,
}

fn parse_options(args: &[String], user_filters: bool) -> Result<Options<'_>, String> {
    let mut options = Options::default();
    let mut filter_args = filter_options::FilterArguments::default();
    let mut args = args.iter().map(String::as_str).peekable();
    while let Some(flag) = args.next() {
        if flag == "--disable-tool-default-read-filters" {
            options.disable_all = match args.peek().copied() {
                Some("true") | Some("false") => args.next() == Some("true"),
                _ => true,
            };
            continue;
        }
        if user_filters {
            if matches!(flag, "-RF" | "--read-filter") {
                let name = args
                    .next()
                    .ok_or_else(|| format!("Missing filter name for {flag}"))?;
                filter_args.enable(name)?;
                continue;
            }
            if let Some(field) = filter_args.number(flag) {
                let value = args
                    .next()
                    .ok_or_else(|| format!("Missing integer for {flag}"))?;
                let integer = value
                    .parse::<i32>()
                    .map_err(|_| format!("Invalid integer for {flag}: {value}"))?;
                if field.replace(integer).is_some() {
                    return Err(format!("{flag} was specified more than once"));
                }
                continue;
            }
        }
        if !matches!(
            flag,
            "-I" | "--input"
                | "-O"
                | "--output"
                | "-R"
                | "--reference"
                | "-DF"
                | "--disable-read-filter"
        ) {
            return Err(format!("Unsupported read traversal argument: {flag}"));
        }
        let value = args
            .next()
            .filter(|v| !v.starts_with('-'))
            .ok_or_else(|| format!("Missing value for {flag}"))?;
        let field = match flag {
            "-I" | "--input" => {
                options.inputs.push(value);
                continue;
            }
            "-O" | "--output" => &mut options.output,
            "-R" | "--reference" => &mut options.reference,
            _ => {
                if value != "WellformedReadFilter" {
                    return Err(format!("Unsupported read filter: {value}"));
                }
                options.disable_wellformed = true;
                continue;
            }
        };
        if field.replace(value).is_some() {
            return Err(format!("This traversal supports a single {flag} value"));
        }
    }
    if options.inputs.is_empty() {
        return Err("Missing required argument --input (-I)".into());
    }
    options.filters = filter_args.resolve(options.disable_all, options.disable_wellformed)?;
    Ok(options)
}

fn validate_dictionary(reference: &Dictionary, reads: &Header, cram: bool) -> HtsResult<()> {
    crate::sequence_dictionary_utils::validateDictionaries(
        "reference",
        reference,
        "reads",
        &reads.seqs,
        cram,
    )
}

type Visit<'a> = dyn FnMut(&mut ReadData, &Header) -> HtsResult<()> + 'a;

fn apply(
    visit: &mut Visit<'_>,
    record: &mut ReadData,
    header: &Header,
    options: &Options<'_>,
) -> HtsResult<()> {
    if !options.disable_all
        && !options.disable_wellformed
        && !crate::wellformed_read_filter::test(record, header)?
    {
        return Ok(());
    }
    for filter in &options.filters {
        if !filter.test(record, header)? {
            return Ok(());
        }
    }
    visit(record, header)
}

pub(crate) fn visit<'a>(args: &'a [String], visitor: &mut Visit<'_>) -> HtsResult<Option<&'a str>> {
    let options = parse_options(args, true)?;
    crate::read_runtime::with_jvm(|env| {
        source::traverse(
            env,
            &options.inputs,
            options.reference,
            Some(&mut |r, h| apply(visitor, r, h, &options)),
        )
        .map(|_| ())
    })?;
    Ok(options.output)
}

pub(crate) fn header_and_output(args: &[String]) -> HtsResult<(Header, &str)> {
    let options = parse_options(args, false)?;
    let output = options
        .output
        .ok_or("Missing required argument --output (-O)")?;
    let header = crate::read_runtime::with_jvm(|env| {
        source::traverse(env, &options.inputs, options.reference, None)
    })?;
    Ok((header, output))
}

pub(crate) fn emit_result(output: Option<&str>, result: &str) -> HtsResult<()> {
    if let Some(output) = output {
        if output.starts_with("file:") {
            crate::read_runtime::with_jvm(|env| {
                crate::optional_text_output::print(env, Some(output), result)
            })?;
        } else {
            fs::write(output, result).map_err(|_| Failure(2, output.into()))?;
        }
    }
    println!("Tool returned:\n{result}");
    Ok(())
}

/// Propagate an HTSJDK exception thrown on the traversal thread through its JDK stream.
#[cfg(feature = "htsjdk-jni")]
fn apply_exception(read: &mut ReadData, error: Failure) -> Failure {
    use crate::java_stack_trace::{self, CallerScope, Site};
    let env = &mut *read.env;
    if !env.exception_check().unwrap_or(false) {
        return error;
    }
    let captured = (|| -> HtsResult<()> {
        let original = env.exception_occurred()?;
        env.exception_clear()?;
        let jdk = crate::jexl_expression_read_tag_value_filter::stream_frames(
            env, &read.obj, &original, true,
        )?;
        let apply_frame = Site::new(
            "org.broadinstitute.hellbender.engine.ReadWalker",
            "lambda$traverse$0",
            "ReadWalker.java",
            100,
        )
        .element(env)?;
        env.throw(original)?;
        java_stack_trace::append_external(env, &apply_frame)?;
        for frame in jdk {
            java_stack_trace::append_external(env, frame.as_obj())?;
        }
        Ok(())
    })();
    if let Err(problem) = captured {
        return crate::reference_types::pending(env, problem);
    }
    java_stack_trace::diagnostic(env, error, &CallerScope::frames())
}

/// Preserve the JDK stream frames of an exception thrown by a ported ReadWalker.apply.
#[cfg(feature = "htsjdk-jni")]
#[cfg(feature = "htsjdk-jni")]
mod filtering {
    #![allow(non_snake_case)]
    use super::{source, HtsResult, ReadData};
    use jni::{objects::JObject, JNIEnv};
    struct Filter<'a> {
        name: &'a str,
        invert: bool,
        failed: u64,
    }
    fn getResolvedInstances(options: &crate::gatk_tool::cli::Options) -> Vec<Filter<'_>> {
        let d = &options.read_filters;
        let mut out = Vec::new();
        if !d.disableToolDefaultReadFilters
            && !d
                .userDisabledReadFilterNames
                .iter()
                .any(|n| n == d.defaultReadFilter())
        {
            out.push(Filter {
                name: d.defaultReadFilter(),
                invert: false,
                failed: 0,
            });
        }
        for (names, invert) in [
            (&d.userEnabledReadFilterNames, false),
            (&d.userEnabledInvertedReadFilterNames, true),
        ] {
            for n in names {
                if !out.iter().any(|f| f.name == n && f.invert == invert) {
                    out.push(Filter {
                        name: n,
                        invert,
                        failed: 0,
                    });
                }
            }
        }
        if out.is_empty() {
            out.push(Filter {
                name: "AllowAllReadsReadFilter",
                invert: false,
                failed: 0,
            });
        }
        out
    }

    // Validate the captured input interval before apply. The record retains its immutable
    // contig in the local JNI frame until ProgressMeter samples the interval.
    #[allow(non_snake_case)]
    fn getReadInterval(read: &mut ReadData) -> HtsResult<Option<i32>> {
        if !read.mapped()? {
            return Ok(None);
        }
        let start = read.getStart()?;
        if start <= 0 || read.getEnd()? < start {
            return Ok(None);
        }
        Ok(Some(start))
    }

    pub(crate) fn traverse<'j>(
        env: &mut JNIEnv<'j>,
        engine: &crate::gatk_tool::GATKTool<'j>,
        opt: &crate::gatk_tool::cli::Options,
        header_obj: &JObject,
        owner: &str,
        meter: &mut crate::progress_meter::ProgressMeter,
        mut apply: impl FnMut(&mut ReadData) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut filters = getResolvedInstances(opt);
        let header = source::getHeader(env, header_obj)?;
        let mut total = 0;
        let mut context = crate::read_filter_library::FilterContext::default();
        if filters
            .iter()
            .any(|f| !f.invert && f.name == "ReadGroupBlackListReadFilter")
        {
            context.blacklist = crate::read_group_black_list_read_filter::parseReadGroupFilters(
                opt.read_filters
                    .arguments
                    .get("read-group-black-list")
                    .map(Vec::as_slice)
                    .unwrap_or_default(),
            )?;
        }
        let _stream =
            crate::java_stack_trace::CallerScope::enter(&[crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.ReadWalker",
                "traverse",
                "ReadWalker.java",
                98,
            )]);
        engine
            .reads
            .records(env, engine.bounds.as_ref(), &mut |read| {
                total += 1;
                let filter_count = filters.len();
                for (index, filter) in filters.iter_mut().enumerate() {
                    // ReadFilterNegate inherits setHeader; it does not initialize its delegate.
                    let missing = jni::objects::JObject::null();
                    let sam_header = if filter.invert { &missing } else { header_obj };
                    if crate::read_filter_library::test(
                        filter.name,
                        read,
                        &header,
                        sam_header,
                        opt,
                        &mut context,
                    )
                    .map_err(|e| {
                        if matches!(
                            filter.name,
                            "JexlExpressionReadTagValueFilter" | "ReadTagValueFilter" |
                            "HmerQualitySymetricReadFilter" | "FlowBasedTPAttributeSymetricReadFilter"
                        ) {
                            crate::jexl_expression_read_tag_value_filter::propagate(
                                read,
                                e,
                                index,
                                filter_count,
                                filter.invert,
                            )
                        } else {
                            e
                        }
                    })? == filter.invert
                    {
                        filter.failed += 1;
                        return Ok(());
                    }
                }
                let interval = getReadInterval(read)?;
                apply(read).map_err(|error| super::apply_exception(read, error))?;
                let (env, contig) = read.retainedContig();
                meter.update(env, |env| match interval {
                    Some(start) => Ok(Some((
                        env.get_string(contig.expect("mapped input contig"))?.into(),
                        start,
                    ))),
                    None => Ok(None),
                })
            })?;
        let mut summary = filters
            .iter()
            .map(|f| {
                format!(
                    "{} read(s) filtered by: {}{} ",
                    f.failed,
                    if f.invert { "NOT " } else { "" },
                    f.name
                )
            })
            .collect::<Vec<_>>();
        if filters.len() > 1 {
            summary.push(format!(
                "{} total reads filtered out of {total} reads processed",
                filters.iter().map(|f| f.failed).sum::<u64>()
            ));
        }
        let mut message = summary.join("\n");
        if filters.len() == 1 {
            message.push('\n');
        }
        crate::logging_utils::log(env, owner, "info", &message)?;
        Ok(())
    }
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) use filtering::traverse;
