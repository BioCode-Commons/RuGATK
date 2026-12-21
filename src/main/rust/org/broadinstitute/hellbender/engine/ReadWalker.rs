//! Traverse local alignments decoded by HTSJDK.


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
pub(crate) fn user_exception_at_apply(
    read: &mut ReadData,
    message: String,
    origin: crate::java_stack_trace::Site,
) -> HtsResult<Failure> {
    user_exception_with_sites_at_apply(
        read, message, "org.broadinstitute.hellbender.exceptions.UserException", &[origin],
    )
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn user_exception_with_sites_at_apply(
    read: &mut ReadData,
    message: String,
    class: &str,
    sites: &[crate::java_stack_trace::Site],
) -> HtsResult<Failure> {
    use crate::java_stack_trace::{CallerScope, Site};
    use std::fmt::Write;
    if !crate::main_program::printStackTraceOnUserExceptions(read.env)? {
        return Ok(Failure(2, message));
    }
    let mut error = Failure(2, format!("{class}: {message}"));
    let limit = if crate::annotation_trace::vm_option(read.env, "StackTraceInThrowable")? == "false" {
        return Ok(crate::reference_types::DetailedFailure(2, message, Some(error.1)));
    } else {
        crate::annotation_trace::vm_option(read.env, "MaxJavaStackTraceDepth")?.parse::<usize>().unwrap_or(0)
    };
    for site in sites {
        error = site.native(error);
    }
    error = Site::new(
        "org.broadinstitute.hellbender.engine.ReadWalker",
        "lambda$traverse$0",
        "ReadWalker.java",
        100,
    )
    .native(error);
    let signal = read
        .env
        .new_object("java/lang/RuntimeException", "()V", &[])?;
    for frame in crate::jexl_expression_read_tag_value_filter::stream_frames(
        read.env, &read.obj, &signal, true,
    )? {
        let display = crate::reference_types::text(read.env, frame.as_obj(), "toString")?;
        write!(error.1, "\n\tat {display}").expect("format into String");
    }
    for caller in CallerScope::frames() {
        error = caller.native(error);
    }
    if limit > 0 {
        error.1 = error.1.lines().take(limit.saturating_add(1)).collect::<Vec<_>>().join("\n");
    }
    Ok(crate::reference_types::DetailedFailure(2, message, Some(error.1)))
}

#[cfg(feature = "htsjdk-jni")]
mod filtering {
    #![allow(non_snake_case)]
    use super::{source, HtsResult, ReadData};
    use jni::{objects::JObject, JNIEnv};
    pub(crate) struct Filter<'a> {
        pub(crate) name: &'a str,
        pub(crate) invert: bool,
        pub(crate) failed: u64,
    }
    pub(crate) fn getResolvedInstances(d:&crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor) -> Vec<Filter<'_>> {
        let mut out = Vec::new();
        if !d.disableToolDefaultReadFilters {
            for name in d.defaults() {
                if !d.userDisabledReadFilterNames.iter().any(|n| n == name) {
                    out.push(Filter { name, invert: false, failed: 0 });
                }
            }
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
        apply: impl FnMut(&mut ReadData) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let message = traverseFiltered(env, engine, opt, header_obj, Some(meter), apply)?;
        crate::logging_utils::log(env, owner, "info", &message)?;
        Ok(())
    }

    pub(crate) fn traverseFiltered<'j>(
        env: &mut JNIEnv<'j>,
        engine: &crate::gatk_tool::GATKTool<'j>,
        opt: &crate::gatk_tool::cli::Options,
        header_obj: &JObject,
        mut meter: Option<&mut crate::progress_meter::ProgressMeter>,
        mut apply: impl FnMut(&mut ReadData) -> HtsResult<()>,
    ) -> HtsResult<String> {
        let mut filters = getResolvedInstances(&opt.read_filters);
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
        // Resolve the leading predicate once, preserving inversion and filter statistics.
        let first_is_wellformed = !header_obj.is_null()
            && filters.first().is_some_and(|f| !f.invert && f.name == "WellformedReadFilter");
        let _stream = meter.is_some().then(||
            crate::java_stack_trace::CallerScope::enter(&[crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.ReadWalker",
                "traverse",
                "ReadWalker.java",
                98,
            )]));
        engine
            .reads
            .records(env, engine.bounds.as_ref(), &mut |read| {
                total += 1;
                let filter_count = filters.len();
                let mut remaining = filters.iter_mut().enumerate();
                if first_is_wellformed {
                    let (_, filter) = remaining.next().expect("resolved leading filter");
                    if !crate::wellformed_read_filter::test(read, &header)? {
                        filter.failed += 1;
                        return Ok(());
                    }
                }
                for (index, filter) in remaining {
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
                            "ReadGroupReadFilter" | "ReadGroupBlackListReadFilter" | "LibraryReadFilter" |
                            "SampleReadFilter" | "PlatformReadFilter" | "PlatformUnitReadFilter" |
                            "ReadGroupHasFlowOrderReadFilter" | "WellformedFlowBasedReadFilter" |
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
                let Some(meter) = meter.as_deref_mut() else { return apply(read); };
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
        Ok(getSummaryLine(&filters, total))
    }

    pub(crate) fn getSummaryLine(filters: &[Filter<'_>], total: u64) -> String {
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
        message
    }
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) use filtering::{traverse, traverseFiltered};
#[cfg(all(feature="htsjdk-jni",feature="jdk-math"))]
pub(crate) use filtering::{getResolvedInstances as resolvedReadFilters, getSummaryLine, Filter};
