//! ReadGroupBlackListReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const blackList: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "read-group-black-list", short: "", kind: "String",
    doc: "A read group filter expression in the form \"attribute:value\", where \"attribute\" is a two character read group attribute such as \"RG\" or \"PU\".",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("ReadGroupBlackListReadFilter"),
        member: "blackList", default_value: "null", collection: true,
        primitive: false, optional: false, expand: true, advanced: false,
        mutex: &[], allowed: &[],
    }),
};
