//! Default traversal over the ordered iterator provided by MultiVariantDataSource.
//! The caller owns the input and the progress meter.
#![allow(non_snake_case)]
use crate::{
    gatk_exception::GATKException,
    instance_method::invoke,
    java_stack_trace::Site,
    reference_types::{exception_if, text, Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::VariantWalker,
    variant_walker_base::{traversalStreamFrames, VariantWalkerBase},
};
use jni::{objects::JObject, JNIEnv};
const OWNER: &str = "org.broadinstitute.hellbender.engine.MultiVariantWalker";
fn applyFailure(
    e: &mut JNIEnv,
    v: &JObject,
    loc: &SimpleInterval,
    err: Failure,
) -> HtsResult<Failure> {
    let cause = exception_if(e, "java/lang/Exception")?;
    if e.exception_check()? {
        return Ok(err);
    }
    let wrapper = GATKException::new(format!(
        "Exception thrown at {}:{} {}",
        loc.getContig(),
        loc.getStart(),
        text(e, v, "toString")?
    ));
    let site = Site::new(OWNER, "lambda$traverse$1", "MultiVariantWalker.java", 145);
    if let Some(t) = cause {
        return wrapper.raise(e, &t, site);
    }
    let mut failure = site.native(wrapper.into_failure());
    let frames = traversalStreamFrames(e, v)?;
    let mut callers = crate::gatk_tool::variantWalkerCallers(false);
    callers[0] = Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool",
        "doWork",
        "GATKTool.java",
        1126,
    );
    let common = frames.len() + 1 + callers.len();
    for frame in frames {
        failure.1.push_str("\n\tat ");
        failure.1.push_str(&frame)
    }
    failure = Site::new(OWNER, "traverse", "MultiVariantWalker.java", 136).native(failure);
    for caller in callers {
        failure = caller.native(failure)
    }
    failure.1.push_str("\nCaused by: ");
    failure.1.push_str(err.2.as_deref().unwrap_or(&err.1));
    failure = Site::new(OWNER, "lambda$traverse$1", "MultiVariantWalker.java", 139).native(failure);
    failure.1.push_str(&format!("\n\t... {common} more"));
    Ok(failure)
}

pub(crate) fn traverse(
    walker: &mut impl VariantWalker,
    e: &mut JNIEnv,
    variants: &JObject,
    mut update: impl FnMut(&mut JNIEnv, &SimpleInterval) -> HtsResult<()>,
) -> HtsResult<()> {
    let pipeline = VariantWalkerBase::new(walker);
    while invoke!(e, variants, "hasNext", "()Z", &[])?.z()? {
        e.with_local_frame(32, |e| -> HtsResult<()> {
            let record = invoke!(e, variants, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let Some(v) = pipeline.getTransformedVariantStream(e, record)? else {
                return Ok(());
            };
            let name = text(e, &v, "getContig")?;
            let start = invoke!(e, &v, "getStart", "()I", &[])?.i()?;
            let end = invoke!(e, &v, "getEnd", "()I", &[])?.i()?;
            let loc = SimpleInterval::new(Some(&name), start, end)
                .map_err(|x| Failure(3, x.to_string()))?;
            if let Err(err) = walker.apply(e, &v, &loc) {
                return Err(applyFailure(e, &v, &loc, err)?);
            }
            update(e, &loc)
        })?;
    }
    Ok(())
}
