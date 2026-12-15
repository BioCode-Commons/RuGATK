//! ReadFilterLibrary and registered single-record predicates used by ReadWalker.
#![allow(non_snake_case)]
use crate::{
    gatk_tool::cli::Options,
    read_walker::{
        fragment_length_filter::FragmentLengthReadFilter,
        mapping_quality_filter::MappingQualityReadFilter, read_length_filter::ReadLengthReadFilter,
        source::Header,
    },
    reference_types::{Failure, HtsResult as Result},
    sam_record_read::ReadData,
};
use jni::{objects::JObject, JNIEnv};
fn text_value(env: &mut JNIEnv, value: &JObject) -> Result<String> {
    crate::reference_types::text(env, value, "toString")
}

pub(crate) fn mateOnSameContigOrNoMappedMate(read: &mut ReadData) -> Result<bool> {
    Ok(read.flags() & 1 == 0 || !read.mate_mapped()? || read.mapped()? && read.sameContig()?)
}

pub(crate) fn test(
    name: &str,
    read: &mut ReadData,
    header: &Header,
    sam_header: &JObject,
    options: &Options,
    context: &mut FilterContext,
) -> Result<bool> {
    testWithDescriptor(name, read, header, sam_header, &options.read_filters, context)
}

pub(crate) fn testWithDescriptor(
    name: &str,
    read: &mut ReadData,
    header: &Header,
    sam_header: &JObject,
    filters: &crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
    context: &mut FilterContext,
) -> Result<bool> {
    let args = &filters.arguments;
    let numbers = &filters.numbers;
    let int = |k: &str, default: i32| numbers.get(k).map(|v| *v as i32).unwrap_or(default);
    let flags = read.flags();
    if sam_header.is_null() {
        let npe = |method: &str, source: &str| {
            Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"{method}\" because \"{source}\" is null"))
        };
        match name{
            "WellformedReadFilter"|"WellformedFlowBasedReadFilter"=>return Err(npe("org.broadinstitute.hellbender.engine.filters.ReadFilter.test(org.broadinstitute.hellbender.utils.read.GATKRead)","this.wellFormedFilter")),
            "AlignmentAgreesWithHeaderReadFilter"=>{
                let method=if read.mapped()?{"htsjdk.samtools.SAMFileHeader.getSequenceIndex(String)"}else{"htsjdk.samtools.SAMFileHeader.getSequence(int)"};
                return Err(npe(method,"header"));
            },
            "ReadGroupBlackListReadFilter"|"LibraryReadFilter"|"SampleReadFilter"|"PlatformReadFilter"|"ReadGroupHasFlowOrderReadFilter"|"PlatformUnitReadFilter"=>{
                let lookup=name!="PlatformUnitReadFilter" || read.getAttributeAsString("PU")?.is_none();
                if lookup && read.hasReadGroup()? {
                    return read_group_npe(read.env, name);
                }
            },
            _=>{}
        }
    }
    Ok(match name {
        "WellformedReadFilter" => crate::wellformed_read_filter::test(read, header)?,
        "AllowAllReadsReadFilter" => true,
        "MappedReadFilter" => read.mapped()?,
        "NotDuplicateReadFilter" => flags & 1024 == 0,
        "NotSecondaryAlignmentReadFilter" => flags & 256 == 0,
        "NotSupplementaryAlignmentReadFilter" => flags & 2048 == 0,
        "PrimaryLineReadFilter" => flags & (256 | 2048) == 0,
        "PassesVendorQualityCheckReadFilter" => flags & 512 == 0,
        "PairedReadFilter" => flags & 1 != 0,
        "FirstOfPairReadFilter" => flags & 1 != 0 && flags & 64 != 0,
        "SecondOfPairReadFilter" => flags & 1 != 0 && flags & 128 != 0,
        "ProperlyPairedReadFilter" => flags & 1 != 0 && flags & 2 != 0,
        "NotProperlyPairedReadFilter" => flags & 1 != 0 && flags & 2 == 0,
        "MappingQualityAvailableReadFilter" => read.getMappingQuality()? != 255,
        "MappingQualityNotZeroReadFilter" => read.getMappingQuality()? != 0,
        "MatchingBasesAndQualsReadFilter" => read.getLength()? == read.getBaseQualityCount()?,
        "HasReadGroupReadFilter" => read.hasReadGroup()?,
        "ReadStrandFilter" => {
            (flags & 16 != 0)
                == args
                    .get("keep-reverse-strand-only")
                    .is_some_and(|v| v.first().is_some_and(|s| s.eq_ignore_ascii_case("true")))
        }
        "ReadLengthEqualsCigarLengthReadFilter" => {
            !read.mapped()? || read.getLength()? as i32 == read.cigarReadLength()?
        }
        "ReadLengthReadFilter" => ReadLengthReadFilter {
            minimum: int("min-read-length", 1),
            maximum: int("max-read-length", i32::MAX),
        }
        .test(read.getLength()? as i32),
        "MappingQualityReadFilter" => MappingQualityReadFilter {
            minimum: int("minimum-mapping-quality", 10),
            maximum: numbers.get("maximum-mapping-quality").map(|v| *v as i32),
        }
        .test(read.getMappingQuality()?),
        "FragmentLengthReadFilter" => FragmentLengthReadFilter {
            minimum: int("min-fragment-length", 0),
            maximum: int("max-fragment-length", 1_000_000),
        }
        .test(flags & 1 != 0, read.getFragmentLength()?),
        "AlignmentAgreesWithHeaderReadFilter" => crate::alignment_agrees_with_header_read_filter::test(read, header)?,
        "CigarContainsNoNOperator" => !read.cigarContainsNOperator()?,
        "NonZeroFragmentLengthReadFilter" => read.getFragmentLength()? != 0,
        "MateOnSameContigOrNoMappedMateReadFilter" => {
            mateOnSameContigOrNoMappedMate(read)?
        }
        "MateDifferentStrandReadFilter" => {
            flags & 1 != 0
                && read.mapped()?
                && read.mate_mapped()?
                && (flags & 32 != 0) != (flags & 16 != 0)
        }
        "MateUnmappedAndUnmappedReadFilter" => {
            read.mapped()? && (flags & 1 == 0 || read.mate_mapped()?)
        }
        "MetricsReadFilter" => {
            crate::metrics_read_filter::MetricsReadFilter::default().test(read)?
        }
        "SeqIsStoredReadFilter" => read.getLength()? > 0,
        "ValidAlignmentEndReadFilter" => {
            !read.mapped()?
                || read
                    .getEnd()?
                    .wrapping_sub(read.getStart()?)
                    .wrapping_add(1)
                    >= 0
        }
        "ValidAlignmentStartReadFilter" => !read.mapped()? || read.getStart()? > 0,
        "NonZeroReferenceLengthAlignmentReadFilter" => read
            .getCigarElements()?
            .iter()
            .any(|e| e.1 > 0 && matches!(e.0.as_str(), "M" | "D" | "N" | "EQ" | "X")),
        "GoodCigarReadFilter" => crate::cigar_utils::isGood(read)?,
        "NotOpticalDuplicateReadFilter" => crate::not_optical_duplicate_read_filter::test(read)?,
        "NonChimericOriginalAlignmentReadFilter" => {
            use crate::add_original_alignment_tags::{getOAContig, OA_TAG_NAME, MATE_CONTIG_TAG_NAME};
            if read.hasAttribute(Some(OA_TAG_NAME))? && read.hasAttribute(Some(MATE_CONTIG_TAG_NAME))? {
                let contig = getOAContig(read)?;
                read.getAttributeAsString(MATE_CONTIG_TAG_NAME)?.as_deref() == Some(contig.as_str())
            } else {
                true
            }
        }
        "ReadGroupReadFilter" => {
            let expected = args.get("keep-read-group").and_then(|v| v.first());
            match expected {
                None => false,
                Some(group) => {
                    if !read.hasReadGroup()? {
                        return read_group_npe(read.env, name);
                    }
                    // The argument is constant for the traversal. Only the record's
                    // checked RG reference is local to the current JNI frame.
                    let expected = match &context.keep_read_group {
                        Some(id) => id,
                        None => {
                            let id = read.env.new_string(group)?;
                            context.keep_read_group.insert(read.env.new_global_ref(id)?)
                        }
                    };
                    read.same_read_group(expected.as_obj())?
                }
            }
        }
        "ReadNameReadFilter" => {
            let x = read
                .env
                .call_method(&read.obj, "getReadName", "()Ljava/lang/String;", &[])?
                .l()?;
            if x.is_null() {
                false
            } else {
                let value = text_value(read.env, &x)?;
                args.get("read-name").is_some_and(|v| v.contains(&value))
            }
        }
        "LibraryReadFilter"
        | "SampleReadFilter"
        | "PlatformReadFilter"
        | "PlatformUnitReadFilter" => {
            let (arg, method) = match name {
                "LibraryReadFilter" => ("library", "getLibrary"),
                "SampleReadFilter" => ("sample", "getSample"),
                "PlatformReadFilter" => ("platform-filter-name", "getPlatform"),
                _ => ("black-listed-lanes", "getPlatformUnit"),
            };
            let value = if name == "PlatformUnitReadFilter" {
                match read.getAttributeAsString("PU")? {
                    Some(x) => Some(x),
                    None => read_group_value(read, sam_header, method)?,
                }
            } else {
                read_group_value(read, sam_header, method)?
            };
            match (value, args.get(arg)) {
                (Some(value), Some(values)) if name == "PlatformReadFilter" => {
                    let v = read.env.new_string(value)?;
                    let upper = crate::reference_types::text(read.env, &v, "toUpperCase")?;
                    let mut hit = false;
                    for raw in values {
                        let x = read.env.new_string(raw)?;
                        if upper.contains(&crate::reference_types::text(
                            read.env,
                            &x,
                            "toUpperCase",
                        )?) {
                            hit = true;
                            break;
                        }
                    }
                    hit
                }
                (Some(value), Some(values)) => {
                    values.contains(&value) != (name == "PlatformUnitReadFilter")
                }
                _ => name == "PlatformUnitReadFilter",
            }
        }
        "AmbiguousBaseReadFilter" => crate::ambiguous_base_read_filter::test(
            read,
            numbers.get("ambig-filter-bases").map(|n| *n as i32),
            *numbers.get("ambig-filter-frac").unwrap_or(&0.05),
        )?,
        "ExcessiveEndClippedReadFilter" => {
            crate::excessive_end_clipped_read_filter::test(read, int("max-clipped-bases", 1000))?
        }
        "OverclippedReadFilter" => crate::overclipped_read_filter::test(
            read,
            int("filter-too-short", 30),
            args.get("dont-require-soft-clips-both-ends")
                .and_then(|vs| vs.first())
                .is_some_and(|s| s.eq_ignore_ascii_case("true")),
        )?,
        "SoftClippedReadFilter" => crate::soft_clipped_read_filter::test(
            read,
            numbers.get("max-soft-clipped-ratio").copied(),
            numbers
                .get("max-soft-clipped-leading-trailing-ratio")
                .copied(),
        )?,
        "ReadTagValueFilter" => crate::read_tag_value_filter::test(
            read,
            args.get("read-filter-tag")
                .and_then(|v| v.first())
                .map(String::as_str),
            numbers.get("read-filter-tag-comp").copied().unwrap_or(0.0) as f32,
            args.get("read-filter-tag-op")
                .and_then(|v| v.first())
                .map(String::as_str)
                .unwrap_or("EQUAL"),
        )?,
        "MateDistantReadFilter" => {
            flags & 1 != 0
                && read.mapped()?
                && read.mate_mapped()?
                && (read
                    .getStart()?
                    .wrapping_sub(
                        read.env
                            .call_method(&read.obj, "getMateAlignmentStart", "()I", &[])?
                            .i()?,
                    )
                    .wrapping_abs()
                    >= int("mate-too-distant-length", 1000)
                    || !read.sameContig()?)
        }
        "ReadGroupBlackListReadFilter" => {
            crate::read_group_black_list_read_filter::test(read, sam_header, &context.blacklist)?
        }
        "IntervalOverlapReadFilter" => crate::interval_overlap_read_filter::test(
            read,
            sam_header,
            args.get("keep-intervals")
                .map(Vec::as_slice)
                .unwrap_or_default(),
            &mut context.intervals,
        )?,
        "ReadGroupHasFlowOrderReadFilter" => flowOrder(read, sam_header, context)?,
        "FlowBasedTPAttributeValidReadFilter" => crate::flow_based_t_p_attribute_valid_read_filter::FlowBasedTPAttributeValidReadFilter(int("read-filter-max-hmer", 12)).test(read)?,
        "FlowBasedTPAttributeSymetricReadFilter" => crate::flow_tp_symmetric_filter::FlowBasedTPAttributeSymetricReadFilter.test(read)?,
        "HmerQualitySymetricReadFilter" => crate::hmer_quality_symmetric_filter::HmerQualitySymetricReadFilter.test(read)?,
        "WellformedFlowBasedReadFilter" => {
            crate::wellformed_read_filter::test(read, header)?
                && flowOrder(read, sam_header, context)?
                && crate::hmer_quality_symmetric_filter::HmerQualitySymetricReadFilter.test(read)?
                && crate::flow_based_t_p_attribute_valid_read_filter::FlowBasedTPAttributeValidReadFilter(12).test(read)?
                && crate::flow_tp_symmetric_filter::FlowBasedTPAttributeSymetricReadFilter.test(read)?
        }
        "JexlExpressionReadTagValueFilter" => {
            if context.jexl.is_none() {
                let expressions = args
                    .get("read-filter-expression")
                    .map(Vec::as_slice)
                    .unwrap_or_default();
                context.jexl=Some(crate::jexl_expression_read_tag_value_filter::JexlExpressionReadTagValueFilter::new(read.env,expressions)?);
            }
            context
                .jexl
                .as_ref()
                .expect("initialized expression filter")
                .test(read)?
        }
        other => {
            return Err(Failure(
                3,
                format!("PrintReads traversal has not been ported for {other}"),
            ))
        }
    })
}
// A negated filter does not receive its delegate's header. Preserve the
// actual Java dereference and its caller chain when the RG lookup is reached.
#[cold]
fn read_group_npe(env: &mut JNIEnv, name: &str) -> Result<bool> {
    use crate::java_stack_trace::{self, Site};
    const UTILS: &str = "org.broadinstitute.hellbender.utils.read.ReadUtils";
    let util = |method, line| Site::new(UTILS, method, "ReadUtils.java", line);
    macro_rules! filter {
        ($class:literal, $method:literal, $line:literal) => {
            Site::new(concat!("org.broadinstitute.hellbender.engine.filters.", $class),
                $method, concat!($class, ".java"), $line)
        };
    }
    let mut frames = Vec::new();
    let message = match name {
        "ReadGroupReadFilter" => {
            frames.push(filter!("ReadGroupReadFilter", "test", 26));
            r#"Cannot invoke "String.equals(Object)" because "rg" is null"#
        }
        "ReadGroupHasFlowOrderReadFilter" => {
            frames.push(Site::new(
                "org.broadinstitute.hellbender.engine.filters.flow.ReadGroupHasFlowOrderReadFilter",
                "test", "ReadGroupHasFlowOrderReadFilter.java", 33));
            r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroup(String)" because "this.samHeader" is null"#
        }
        _ => {
            frames.push(util("getSAMReadGroupRecord", 231));
            match name {
                "SampleReadFilter" => frames.extend([util("getSampleName", 282),
                    filter!("SampleReadFilter", "test", 36)]),
                "LibraryReadFilter" => frames.extend([util("getLibrary", 269),
                    filter!("LibraryReadFilter", "test", 33)]),
                "PlatformReadFilter" => frames.extend([util("getPlatform", 243),
                    filter!("PlatformReadFilter", "test", 37)]),
                "PlatformUnitReadFilter" => frames.extend([util("getPlatformUnit", 256),
                    filter!("PlatformUnitReadFilter", "getPlatformUnit", 52),
                    filter!("PlatformUnitReadFilter", "test", 42)]),
                "ReadGroupBlackListReadFilter" => frames.push(
                    filter!("ReadGroupBlackListReadFilter", "test", 94)),
                _ => unreachable!("read group filter"),
            }
            r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroup(String)" because "header" is null"#
        }
    };
    env.throw_new("java/lang/NullPointerException", message)?;
    java_stack_trace::visit_pending(env, |env, t| java_stack_trace::add_frames(env, t, &frames))?;
    Err(jni::errors::Error::JavaException.into())
}

fn read_group_value(
    read: &mut ReadData,
    sam_header: &JObject,
    method: &str,
) -> Result<Option<String>> {
    let group = crate::read_utils::getSAMReadGroupRecord(read, sam_header)?;
    if group.is_null() {
        return Ok(None);
    }
    let value = read
        .env
        .call_method(&group, method, "()Ljava/lang/String;", &[])?
        .l()?;
    if value.is_null() {
        Ok(None)
    } else {
        Ok(Some(text_value(read.env, &value)?))
    }
}
#[derive(Default)]
pub(crate) struct FilterContext {
    keep_read_group: Option<jni::objects::GlobalRef>,
    jexl: Option<crate::jexl_expression_read_tag_value_filter::JexlExpressionReadTagValueFilter>,
    flow_order_warned: bool,
    intervals: Option<Vec<crate::genome_loc::GenomeLoc>>,
    pub(crate) blacklist: Vec<(String, String)>,
}
fn flowOrder(
    read: &mut ReadData,
    sam_header: &JObject,
    context: &mut FilterContext,
) -> Result<bool> {
    let result = read_group_value(read, sam_header, "getFlowOrder")?.is_some();
    if !result && !context.flow_order_warned {
        crate::logging_utils::log(
            read.env,
            "org.broadinstitute.hellbender.engine.filters.flow.ReadGroupHasFlowOrderReadFilter",
            "warn",
            "at least one of  readgroup is missing or missing a flow order.",
        )?;
        context.flow_order_warned = true;
    }
    Ok(result)
}
