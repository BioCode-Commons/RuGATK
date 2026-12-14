//! IntervalOverlapReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const intervalStrings: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "keep-intervals",
        short: "",
        kind: "String",
        doc: "One or more genomic intervals to keep",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("IntervalOverlapReadFilter"),
                member: "intervalStrings",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: false,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    sam_header: &jni::objects::JObject,
    strings: &[String],
    detector: &mut Option<Vec<crate::genome_loc::GenomeLoc>>,
) -> crate::reference_types::HtsResult<bool> {
    if detector.is_none() {
        crate::logging_utils::log(read.env,"org.broadinstitute.hellbender.engine.filters.IntervalOverlapReadFilter","warn","You are using the IntervalOverlapReadFilter to subset your input, this is a very slow operation and it will usually be preferable to use the '-L' command or provide an interval list file for a sorted and indexed input file")?;
        if sam_header.is_null() {
            return Err(crate::reference_types::Failure(3,"java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSequenceDictionary()\" because \"this.samHeader\" is null".into()));
        }
        let dict = crate::reference_types::dictionary(read.env, sam_header)?;
        *detector = Some(crate::interval_utils::loadIntervals(
            read.env, strings, &dict, false, true, 0,
        )?);
    }
    if !read.mapped()? {
        return Ok(detector
            .as_ref()
            .is_some_and(|v| v.contains(&crate::genome_loc::GenomeLoc::UNMAPPED)));
    }
    let index = read.getReferenceIndex()?;
    let start = read.getStart()?;
    let end = read.getEnd()?;
    let intervals = detector.as_deref().unwrap_or_default();
    let i =
        intervals.partition_point(|iv| iv.index < index || iv.index == index && iv.stop < start);
    Ok(intervals
        .get(i)
        .is_some_and(|iv| iv.index == index && iv.start <= end))
}
