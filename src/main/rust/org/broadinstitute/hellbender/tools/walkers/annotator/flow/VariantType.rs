use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_VARIANT_TYPE]
}

pub(super) fn annotate<'j>(
    base: &mut FlowAnnotatorBase,
    env: &mut JNIEnv<'j>,
    ctx: &Window,
) -> HtsResult<JObject<'j>> {
    let mut data = Alleles::new(env, ctx.vc)?;
    base.annotateHmer(env, ctx, &mut data, "VariantType")?;
    let map = env.new_object("java/util/HashMap", "()V", &[])?;
    let value = string_key(env, data.variantType())?;
    put(env, &map, getKeyNames()[0], &value)?;
    Ok(map)
}
