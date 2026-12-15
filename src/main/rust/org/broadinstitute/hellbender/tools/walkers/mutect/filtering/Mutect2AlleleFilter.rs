//! Collect genotype measurements for each variant allele in source order.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};
pub(crate) fn getDataByAllele<'j, T>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    get_data: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<(JObject<'j>, Vec<T>)>> {
    data_by_allele(env, vc, "getAlleles", get_data)
}
pub(crate) fn getAltDataByAllele<'j, T>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    get_data: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<(JObject<'j>, Vec<T>)>> {
    data_by_allele(env, vc, "getAlternateAlleles", get_data)
}
fn data_by_allele<'j, T>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    accessor: &str,
    get_data: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<(JObject<'j>, Vec<T>)>> {
    let alleles = env
        .call_method(vc, accessor, "()Ljava/util/List;", &[])?
        .l()?;
    let size = env.call_method(&alleles, "size", "()I", &[])?.i()?;
    let mut by_allele = Vec::with_capacity(size as usize);
    for i in 0..size {
        let key = env
            .call_method(&alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;
        by_allele.push((key, Vec::new()));
    }
    combineDataByAllele(env, vc, &mut by_allele, get_data)?;
    Ok(by_allele)
}
fn combineDataByAllele<T>(
    env: &mut JNIEnv,
    vc: &JObject,
    data: &mut [(JObject, Vec<T>)],
    mut get_data: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<()> {
    let genotypes = env
        .call_method(
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[],
        )?
        .l()?;
    let it = env
        .call_method(genotypes, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let g = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            if let Some(values) = get_data(env, &g)? {
                for ((_, entries), v) in data.iter_mut().zip(values) {
                    entries.push(v);
                }
            }
            Ok(())
        })?;
    }
    Ok(())
}
