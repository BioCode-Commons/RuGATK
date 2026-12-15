//! GetSampleName reads the merged header during GATKTool.onTraversalStart.
//! The tool requires reads but never traverses the individual records.
use crate::{
    command_line_program::{Argument, Cardinality},
    gatk_tool::{cli, GATKTool},
    java_stack_trace::{self, AtJavaSite, CallerScope, Site},
    reference_types::{exception_if, Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub(crate) const SUMMARY: &str = "Emit a single sample name from the bam header into an output file. The sample name is that in the read group (RG) sample (SM) field";
pub(crate) const OUTPUT_DOC: &str = "Output file with only the sample name in it.";
pub(crate) const URL_ENCODING: Argument = Argument {
    name: "use-url-encoding",
    short: "encode",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "Apply URL encoding to convert spaces and other special characters in sample name.",
};

fn site(line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.GetSampleName",
        "onTraversalStart",
        "GetSampleName.java",
        line,
    )
}

fn user_error(message: String, line: i32, class: &str) -> Failure {
    let mut sites = vec![site(line)];
    sites.extend(CallerScope::frames());
    Failure(2, message).with_java_trace(class, &sites)
}

fn bad_input(message: &str, line: i32) -> Failure {
    user_error(
        format!("Bad input: {message}"),
        line,
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
    )
}

fn samples<'j>(env: &mut JNIEnv<'j>, header: &JObject) -> HtsResult<JObject<'j>> {
    let groups = if header.is_null() {
        JObject::null()
    } else {
        env.call_method(header, "getReadGroups", "()Ljava/util/List;", &[])?
            .l()?
    };
    if groups.is_null() {
        return Err(bad_input(
            "The given input bam has no header or no read groups.  Cannot determine a sample name.",
            85,
        ));
    }
    let count = env.call_method(&groups, "size", "()I", &[])?.i()?;
    if count == 0 {
        return Err(bad_input("The given bam input has no sample names.", 91));
    }
    // Stream.distinct() preserves encounter order, including a possible null SM.
    let names = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
    for index in 0..count {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let group = env
                .call_method(&groups, "get", "(I)Ljava/lang/Object;", &[index.into()])?
                .l()?;
            let sample = env
                .call_method(group, "getSample", "()Ljava/lang/String;", &[])?
                .l()?;
            env.call_method(&names, "add", "(Ljava/lang/Object;)Z", &[(&sample).into()])?;
            Ok(())
        })?;
    }
    Ok(names)
}

fn write_samples(
    env: &mut JNIEnv,
    names: &JObject,
    writer: &JObject,
    encode: bool,
) -> HtsResult<()> {
    let iter = env
        .call_method(names, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let delimiter = env.new_string("\n")?;
    let joined = env.new_object(
        "java/util/StringJoiner",
        "(Ljava/lang/CharSequence;)V",
        &[(&delimiter).into()],
    )?;
    let charset = if encode {
        env.new_string("UTF-8")?.into()
    } else {
        JObject::null()
    };
    while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let mut sample = env
                .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            if encode {
                sample = env
                    .call_static_method(
                        "java/net/URLEncoder",
                        "encode",
                        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
                        &[(&sample).into(), (&charset).into()],
                    )?
                    .l()?;
            }
            env.call_method(
                &joined,
                "add",
                "(Ljava/lang/CharSequence;)Ljava/util/StringJoiner;",
                &[(&sample).into()],
            )?;
            Ok(())
        })?;
    }
    let text = env
        .call_method(joined, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    env.call_method(writer, "write", "(Ljava/lang/String;)V", &[(&text).into()])
        .at_pending(env, site(98))?;
    Ok(())
}

pub(crate) fn on_traversal_start<'j>(
    env: &mut JNIEnv<'j>,
    engine: &GATKTool<'j>,
    output: &str,
    encode: bool,
) -> HtsResult<()> {
    let _work = CallerScope::enter(&[Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool",
        "doWork",
        "GATKTool.java",
        1124,
    )]);
    let header = engine.getHeaderForReads(env)?;
    let names = samples(env, &header)?;
    // The original opens the writer after deduplication and before encoding.
    let result = (|| -> HtsResult<()> {
        let stream = crate::gatk_path::getOutputStream(env, output).map_err(|e| {
            let e = Site::new(
                "org.broadinstitute.hellbender.engine.GATKPath",
                "getOutputStream",
                "GATKPath.java",
                126,
            )
            .callback_error(env, e);
            site(94).propagates(env, e)
        })?;
        let writer = env.new_object(
            "java/io/OutputStreamWriter",
            "(Ljava/io/OutputStream;)V",
            &[(&stream).into()],
        )?;
        let body = write_samples(env, &names, &writer, encode);
        let close_site = site(if body.is_err() { 94 } else { 99 });
        crate::record_table::finish(env, body, |env| {
            env.call_method(&writer, "close", "()V", &[]).at_pending(env, close_site)?;
            Ok(())
        })
    })();
    if result.is_err() {
        if let Some(cause) = exception_if(env, "java/io/IOException")? {
            return Err(crate::user_exception::file_error(
                env,
                "org/broadinstitute/hellbender/exceptions/UserException",
                format!("Could not write to output file {output}."),
                &cause,
                None,
                site(100),
            )?);
        }
    }
    result.map_err(|error| java_stack_trace::diagnostic(env, error, &CallerScope::frames()))
}

pub fn run(args: &[String]) -> Result<(), String> {
    crate::read_runtime::with_header_jvm(|env| {
        cli::execute_in_jvm(cli::ReadTool::SampleName, args.to_vec(), env)
    })
    .map_err(|e| e.1)
}
