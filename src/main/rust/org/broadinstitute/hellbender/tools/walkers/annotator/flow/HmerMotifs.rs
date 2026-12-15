use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_LEFT_MOTIF, keys::FLOW_RIGHT_MOTIF]
}

pub(super) fn annotate<'j>(
    base: &mut FlowAnnotatorBase,
    env: &mut JNIEnv<'j>,
    ctx: &Window,
) -> HtsResult<JObject<'j>> {
    let mut data = Alleles::new(env, ctx.vc)?;
    base.getLeftMotif(env, ctx, &mut data)?;
    base.annotateHmer(env, ctx, &mut data, "HmerMotifs")?;
    base.getRightMotif(env, ctx, &mut data)?;
    data.asAttributes(env, getKeyNames())
}
