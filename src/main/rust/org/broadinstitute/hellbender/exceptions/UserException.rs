//! GATK 4.7.0.0 UserException. Only the path-based BadTempDir constructor is ported.
#[allow(non_snake_case)]
pub(crate) mod BadTempDir {
    use crate::java_stack_trace::{self, CallerScope, Site};
    use crate::reference_types::{DetailedFailure, Failure, HtsResult};
    use crate::standard_argument_definitions::TMP_DIR_NAME;
    use jni::{objects::JObject, JNIEnv};

    pub(crate) const CLASS: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadTempDir";

    /// BadTempDir(Path tmpDir, String message, Throwable cause).
    pub(crate) fn new_path(
        env: &mut JNIEnv,
        tmp_dir: &JObject,
        message: &JObject,
        cause: &JObject,
        cause_site: Site,
        throw_site: Site,
    ) -> HtsResult<Failure> {
        let path = crate::io_utils::getAbsolutePathWithoutFileProtocol(env, tmp_dir)?;
        let template = env.new_string(format!(
            "Failure working with the tmp directory %s. Try changing the tmp dir with with --{TMP_DIR_NAME} on the command line.  Exact error was %s"
        ))?;
        let args = env.new_object_array(2, "java/lang/Object", JObject::null())?;
        env.set_object_array_element(&args, 0, &path)?;
        env.set_object_array_element(&args, 1, message)?;
        let formatted = env.call_static_method(
            "java/lang/String", "format", "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&template).into(), (&args).into()],
        )?.l()?;
        let formatted = jni::objects::JString::from(formatted);
        let text: String = env.get_string(&formatted)?.into();
        java_stack_trace::add_frames(env, cause, &[cause_site])?;
        let wrapper = java_stack_trace::wrap_native_cause(env, cause, &formatted, CLASS, throw_site)?;
        let mut callers = CallerScope::frames();
        // The read engine's scope also covers runTool. Its current catch site
        // replaces that placeholder frame during startup.
        if callers.first().is_some_and(|site| site.method == "instanceMainPostParseArgs") {
            callers.remove(0);
        }
        if callers.is_empty() {
            callers.extend(crate::command_line_program::commandLineCallerSites());
        }
        let rendered = java_stack_trace::diagnostic(env, wrapper, &callers);
        Ok(DetailedFailure(2, text, Some(rendered.1)))
    }
}
