//! ReadGroupBlackListReadFilter argument declarations for the GATK read filter descriptor.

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
