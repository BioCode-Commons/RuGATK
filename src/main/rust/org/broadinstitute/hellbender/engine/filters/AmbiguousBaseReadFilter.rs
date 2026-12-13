//! AmbiguousBaseReadFilter argument declarations for the GATK read filter descriptor.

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
