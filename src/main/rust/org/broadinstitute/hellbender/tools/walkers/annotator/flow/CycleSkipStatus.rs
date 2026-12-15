use super::*;

pub(super) fn getKeyNames() -> &'static [&'static str] {
    &[keys::FLOW_CYCLESKIP_STATUS]
}

pub(super) fn isActualFlowOrderRequired() -> bool {
    true
}

pub(super) fn annotate<'j>(
    base: &mut FlowAnnotatorBase,
    env: &mut JNIEnv<'j>,
    ctx: &Window,
) -> HtsResult<JObject<'j>> {
    let mut data = Alleles::new(env, ctx.vc)?;
    let mut local = LocalContext {
        generateAnnotation: true,
    };
    let order = base
        .establishFlowOrder(env, "CycleSkipStatus", &mut local, None)?
        .to_owned();
    base.isHmerIndel(env, ctx, &mut data, &order)?;
    base.getLeftMotif(env, ctx, &mut data)?;
    base.getRightMotif(env, ctx, &mut data)?;
    data.cycleSkip(&order)?;
    if !local.generateAnnotation {
        return Ok(empty_map(env)?);
    }
    data.asAttributes(env, getKeyNames())
}
