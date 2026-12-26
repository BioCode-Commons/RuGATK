//! AmbiguousBaseReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "jvm-free")]
pub(crate) fn test(bases: &[u8], fraction: f64, maximum: Option<i32>) -> bool {
    let limit = maximum.unwrap_or_else(|| (f64::from(bases.len() as i32) * fraction) as i32);
    let mut count = 0;
    for &base in bases {
        if !crate::base_utils::isRegularBase(base) {
            count += 1;
            if count > limit { return false; }
        }
    }
    true
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxAmbiguousBaseFraction: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "ambig-filter-frac",
        short: "",
        kind: "Double",
        doc: "Threshold fraction of ambiguous bases",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("AmbiguousBaseReadFilter"),
                member: "maxAmbiguousBaseFraction",
                default_value: "0.05",
                collection: false,
                primitive: true,
                optional: true,
                expand: false,
                advanced: false,
                mutex: &["ambig-filter-bases"],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxAmbiguousBases: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "ambig-filter-bases", short: "", kind: "Integer",
    doc: "Threshold number of ambiguous bases. If null, uses threshold fraction; otherwise, overrides threshold fraction.",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("AmbiguousBaseReadFilter"),
        member: "maxAmbiguousBases", default_value: "null", collection: false,
        primitive: false, optional: true, expand: false, advanced: false,
        mutex: &["ambig-filter-frac"], allowed: &[],
    }),
};

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    maximum: Option<i32>,
    fraction: f64,
) -> crate::reference_types::HtsResult<bool> {
    let limit = maximum.unwrap_or((read.getLength()? as f64 * fraction) as i32);
    let obj = read
        .env
        .call_method(&read.obj, "getReadBases", "()[B", &[])?
        .l()?;
    let bases = read
        .env
        .convert_byte_array(jni::objects::JByteArray::from(obj))?;
    let mut ambiguous = 0;
    for base in bases {
        if !crate::base_utils::isRegularBase(base) {
            ambiguous += 1;
            if ambiguous > limit {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
