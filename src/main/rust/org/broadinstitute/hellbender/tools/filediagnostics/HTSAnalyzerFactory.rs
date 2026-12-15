use super::*;
fn site(n: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.filediagnostics.HTSAnalyzerFactory",
        "getFileAnalyzer",
        "HTSAnalyzerFactory.java",
        n,
    )
}
pub(super) fn getFileAnalyzer<'j>(
    env: &mut JNIEnv<'j>,
    input: Option<&GlobalRef>,
    out: Option<&GlobalRef>,
    limit: i64,
) -> HtsResult<HTSAnalyzer<'j>> {
    let Some(input) = input else {
        env.throw_new("java/lang/NullPointerException",r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()" because "inputPath" is null"#)?;
        return Err(site(12).propagates(env, jni::errors::Error::JavaException));
    };
    let input = env.new_local_ref(input.as_obj())?;
    let raw = crate::reference_types::text(env, &input, "getRawInputString")?;
    let output = match out {
        Some(path) => env.new_local_ref(path.as_obj())?,
        None => JObject::null(),
    };
    program::system_line(env, "out", &raw)?;
    if env.call_method(&input, "isCram", "()Z", &[])?.z()? {
        let fos = hts_analyzer::open(
            env,
            &output,
            cram_analyzer::site("<init>", 42),
            cram_analyzer::site("<init>", 44),
        )
        .at(env, site(14))?;
        return Ok(HTSAnalyzer::Cram { input, fos, limit });
    }
    for (key, n) in [("CRAM_INDEX", 16), ("BAI_INDEX", 18)] {
        let ext = env
            .get_static_field(
                "htsjdk/samtools/util/FileExtensions",
                key,
                "Ljava/lang/String;",
            )?
            .l()?;
        if env
            .call_method(
                &input,
                "hasExtension",
                "(Ljava/lang/String;)Z",
                &[(&ext).into()],
            )?
            .z()?
        {
            if key == "BAI_INDEX" {
                return Ok(HTSAnalyzer::Bai { input, output });
            }
            let fos = hts_analyzer::open(
                env,
                &output,
                crai_analyzer::site("<init>", 21),
                crai_analyzer::site("<init>", 24),
            )
            .at(env, site(n))?;
            return Ok(HTSAnalyzer::Crai { input, fos });
        }
    }
    env.throw_new(
        hts_analyzer::RUNTIME,
        format!("Unsupported diagnostic file type: {raw}"),
    )?;
    Err(site(20).propagates(env, jni::errors::Error::JavaException))
}
