use super::*;
use hts_analyzer::{asString, emitln, forEach, wrap, RUNTIME};
pub(super) fn site(method: &'static str, n: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.filediagnostics.CRAIAnalyzer",
        method,
        "CRAIAnalyzer.java",
        n,
    )
}
pub(super) fn doAnalysis(env: &mut JNIEnv, input: &JObject, fos: &JObject) -> HtsResult<()> {
    let at = |n| site("doAnalysis", n);
    let stream = env
        .call_method(input, "getInputStream", "()Ljava/io/InputStream;", &[])
        .map_err(|e| {
            Site::new(
                "org.broadinstitute.hellbender.engine.GATKPath",
                "getInputStream",
                "GATKPath.java",
                98,
            )
            .callback_error(env, e)
        })
        .at(env, at(41))?
        .l()?;
    let result = crate::java_stack_trace::with_close(env, &stream, (at(45), at(41)), |env| {
        let index = env
            .call_static_method(
                "htsjdk/samtools/CRAMCRAIIndexer",
                "readIndex",
                "(Ljava/io/InputStream;)Lhtsjdk/samtools/cram/CRAIIndex;",
                &[(&stream).into()],
            )
            .at(env, at(42))?
            .l()?;
        emitln(
            env,
            fos,
            "\nSeqId AlignmentStart AlignmentSpan ContainerOffset SliceOffset SliceSize\n",
            site,
            30,
        )
        .at(env, at(43))?;
        let entries = env
            .call_method(index, "getCRAIEntries", "()Ljava/util/List;", &[])?
            .l()?;
        forEach(env, &entries, |env, e| {
            let line = asString(env, e)?;
            emitln(env, fos, &line, site, 30)
        })
        .at(env, at(44))
    });
    wrap(env, result, "java/io/IOException", RUNTIME, at(46))
}
