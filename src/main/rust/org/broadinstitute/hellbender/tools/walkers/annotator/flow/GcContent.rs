use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_GC_CONTENT]
}

pub(super) fn annotate<'j>(
    base: &mut FlowAnnotatorBase,
    env: &mut JNIEnv<'j>,
    ctx: &Window,
) -> HtsResult<JObject<'j>> {
    base.gcContent(env, ctx, getKeyNames()[0])
}
