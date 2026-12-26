//! VCF decoding used by FilterFuncotations.
use super::{
    exception,
    funcotation_map::{createAsAllTableFuncotationsFromVcf, FuncotationMap},
    HtsResult, Value, VC,
};
pub(super) const FUNCOTATOR_VCF_FIELD_NAME: &str = "FUNCOTATION";
pub(super) const SHOULD_NEVER_REACH_HERE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";
pub(super) fn extractFuncotatorKeysFromHeaderDescription(
    description: &str,
) -> HtsResult<Vec<&str>> {
    let names = description.split(": ").nth(1).ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            "Index 1 out of bounds for length 1",
        )
    })?;
    Ok(names.split('|').collect())
}
pub(super) fn createAlleleToFuncotationMapFromFuncotationVcfAttribute<'a>(
    keys: &[&'a str],
    v: &'a VC,
    transcript: &str,
) -> HtsResult<Vec<FuncotationMap<'a>>> {
    let alleles = match v.getAttribute(FUNCOTATOR_VCF_FIELD_NAME) {
        None | Some(Value::Null) => &[][..],
        Some(Value::List(list)) => list.as_slice(),
        Some(single) => std::slice::from_ref(single),
    };
    if alleles.len() != v.getAlternateAlleles().len() {
        return Err(exception(
            SHOULD_NEVER_REACH_HERE,
            "Could not parse FUNCOTATION field properly.",
        ));
    }
    // Each alternate allele has its own map. No transcript is merged between alleles.
    alleles
        .iter()
        .map(|attribute| match attribute {
            Value::String(text) => createAsAllTableFuncotationsFromVcf(transcript, keys, text),
            Value::Missing => createAsAllTableFuncotationsFromVcf(transcript, keys, "."),
            _ => Err(exception(
                SHOULD_NEVER_REACH_HERE,
                "Could not parse FUNCOTATION field properly.",
            )),
        })
        .collect()
}
