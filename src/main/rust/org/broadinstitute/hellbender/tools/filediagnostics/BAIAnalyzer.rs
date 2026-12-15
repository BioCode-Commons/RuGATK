use super::*;
pub(super) fn doAnalysis(env: &mut JNIEnv, input: &JObject, output: &JObject) -> HtsResult<()> {
    let at = Site::new(
        "org.broadinstitute.hellbender.tools.filediagnostics.BAIAnalyzer",
        "doAnalysis",
        "BAIAnalyzer.java",
        24,
    );
    let label = if output.is_null() {
        "null".into()
    } else {
        hts_analyzer::asString(env, output)?
    };
    program::system_line(env, "out", &format!("\nOutput written to {label}\n"))?;
    let path = crate::gatk_path::toPath(env, input).at(env, at)?;
    let source = env
        .call_method(path, "toFile", "()Ljava/io/File;", &[])
        .at(env, at)?
        .l()?;
    if output.is_null() {
        env.throw_new("java/lang/NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()" because "this.outputPath" is null"#)?;
        return Err(at.propagates(env, jni::errors::Error::JavaException));
    }
    let raw = env
        .call_method(output, "getRawInputString", "()Ljava/lang/String;", &[])
        .at(env, at)?
        .l()?;
    let target = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&raw).into()])?;
    env.call_static_method(
        "htsjdk/samtools/BAMIndexer",
        "createAndWriteIndex",
        "(Ljava/io/File;Ljava/io/File;Z)V",
        &[(&source).into(), (&target).into(), true.into()],
    )
    .at(env, at)?;
    Ok(())
}
