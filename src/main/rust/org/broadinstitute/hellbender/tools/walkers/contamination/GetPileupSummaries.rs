//! Site-frequency and completion decisions from GetPileupSummaries in GATK 4.7.0.0.
#![allow(non_snake_case)]

/// The two CLI limits are exclusive. Both comparisons reject NaN.
pub fn alleleFrequencyInRange(minimum: f64, frequency: f64, maximum: f64) -> bool {
    minimum < frequency && frequency < maximum
}

/// An empty traversal succeeds. Missing AF is fatal only when no qualifying variant had AF.
pub fn onTraversalSuccess(saw_without_frequency: bool, saw_with_frequency: bool) -> bool {
    !saw_without_frequency || saw_with_frequency
}

pub const fn requiresReads() -> bool { true }
pub const fn requiresReference() -> bool { false }
pub const fn requiresIntervals() -> bool { true }
pub const fn requiresFeatures() -> bool { true }

#[cfg(feature = "htsjdk-jni")]
pub fn getDefaultReadFilters<'j>(env: &mut jni::JNIEnv<'j>) -> jni::errors::Result<jni::objects::JObject<'j>> {
    const LIBRARY: &str = "org/broadinstitute/hellbender/engine/filters/ReadFilterLibrary";
    const FILTERS: [(&str, &str); 9] = [
        ("MAPPING_QUALITY_AVAILABLE", "MappingQualityAvailableReadFilter"),
        ("MAPPING_QUALITY_NOT_ZERO", "MappingQualityNotZeroReadFilter"),
        ("MAPPED", "MappedReadFilter"),
        ("PRIMARY_LINE", "PrimaryLineReadFilter"),
        ("NOT_DUPLICATE", "NotDuplicateReadFilter"),
        ("PASSES_VENDOR_QUALITY_CHECK", "PassesVendorQualityCheckReadFilter"),
        ("NON_ZERO_REFERENCE_LENGTH_ALIGNMENT", "NonZeroReferenceLengthAlignmentReadFilter"),
        ("MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE", "MateOnSameContigOrNoMappedMateReadFilter"),
        ("GOOD_CIGAR", "GoodCigarReadFilter"),
    ];
    let filters = env.new_object("java/util/ArrayList", "()V", &[])?;
    let mapping_quality = env.new_object(
        "org/broadinstitute/hellbender/engine/filters/MappingQualityReadFilter",
        "(I)V", &[50.into()],
    )?;
    env.call_method(&filters, "add", "(Ljava/lang/Object;)Z", &[(&mapping_quality).into()])?;
    let library = env.find_class(LIBRARY)?;
    for (name, class) in FILTERS {
        let descriptor = format!("L{LIBRARY}${class};");
        let filter = env.get_static_field(&library, name, descriptor)?.l()?;
        env.call_method(&filters, "add", "(Ljava/lang/Object;)Z", &[(&filter).into()])?;
    }
    let wellformed = env.new_object(
        "org/broadinstitute/hellbender/engine/filters/WellformedReadFilter", "()V", &[],
    )?;
    env.call_method(&filters, "add", "(Ljava/lang/Object;)Z", &[(&wellformed).into()])?;
    Ok(filters)
}
