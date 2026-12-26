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

#[allow(non_snake_case)]
pub(crate) fn parseReadGroupFilters(
    raw: &[String],
) -> crate::failure::HtsResult<Vec<(String, String)>> {
    let mut filters = Vec::new();
    for expression in raw {
        let (tag, value) = expression.split_once(':').ok_or_else(|| {
            crate::failure::Failure(
                2,
                format!("Invalid read group filter: {expression}, format is <TAG>:<SUBSTRING>"),
            )
        })?;
        if tag.encode_utf16().count() != 2 {
            return Err(crate::failure::Failure(
                2,
                format!("Tag is not two characters: {expression}, format is <TAG>:<SUBSTRING>"),
            ));
        }
        filters.push((tag.to_owned(), value.to_owned()));
    }
    Ok(filters)
}

#[cfg(feature = "jvm-free")]
pub(crate) fn test_native(
    group: Option<&ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord>,
    terms: &[(String, String)],
) -> bool {
    let Some(group) = group else { return true };
    !terms.iter().any(|(tag, value)| {
        let actual = if matches!(tag.as_str(), "ID" | "RG") {
            group.getId()
        } else {
            group.getAttribute(tag)
        };
        actual == Some(value.as_str())
    })
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    sam_header: &jni::objects::JObject,
    terms: &[(String, String)],
) -> crate::reference_types::HtsResult<bool> {
    let row = crate::read_utils::getSAMReadGroupRecord(read, sam_header)?;
    if row.is_null() {
        return Ok(true);
    }
    for (tag, expected) in terms {
        let actual = if matches!(tag.as_str(), "ID" | "RG") {
            read.env
                .call_method(&row, "getId", "()Ljava/lang/String;", &[])?
                .l()?
        } else {
            let key = read.env.new_string(tag)?;
            read.env
                .call_method(
                    &row,
                    "getAttribute",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into()],
                )?
                .l()?
        };
        if !actual.is_null()
            && crate::reference_types::text(read.env, &actual, "toString")? == *expected
        {
            return Ok(false);
        }
    }
    Ok(true)
}
