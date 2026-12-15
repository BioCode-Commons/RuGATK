use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_HMER_INDEL_LENGTH]
}

pub(super) fn annotate<'j>(
    base: &mut FlowAnnotatorBase,
    env: &mut JNIEnv<'j>,
    ctx: &Window,
    name: &str,
) -> HtsResult<JObject<'j>> {
    let mut data = Alleles::new(env, ctx.vc)?;
    base.annotateHmer(env, ctx, &mut data, name)?;
    let keys = if name == "HmerIndelNuc" {
        hmer_indel_nuc::getKeyNames()
    } else {
        getKeyNames()
    };
    data.asAttributes(env, if data.hasHmer { keys } else { &[] })
}
