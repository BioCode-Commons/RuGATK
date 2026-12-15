//! DRAGstr parameter files, including the original JDK number grammar and
//! PrintWriter formatting. The input uses Paths.get on the raw path string.
//! Output goes through GATKPath, as in DragstrParamUtils in GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams,
    java_stack_trace::{with_close, Site},
    reference_types::{exception_if, text, Failure, HtsResult},
};
use jni::{
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};
use std::collections::HashMap;

pub const GOP_TABLE_NAME: &str = "GOP";
pub const GCP_TABLE_NAME: &str = "GCP";
pub const API_TABLE_NAME: &str = "API";
const LINE_BUILDER_BUFFER_SIZE: usize = 1024;
type Matrix = Vec<Vec<f64>>;
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.dragstr.DragstrParamUtils",
        method,
        "DragstrParamUtils.java",
        line,
    )
}
fn bad(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Bad input: {message}"))
}
fn readError(env: &mut JNIEnv, name: &str, error: Failure, opening: bool) -> HtsResult<Failure> {
    let Some(cause) = exception_if(env, "java/io/IOException")? else {
        return Ok(error);
    };
    let msg = env
        .call_method(&cause, "getMessage", "()Ljava/lang/String;", &[])?
        .l()?;
    let message = if msg.is_null() {
        let class = env.get_object_class(&cause)?;
        text(env, &class, "getName")?
    } else {
        env.get_string(&JString::from(msg))?.into()
    };
    let lines = if opening {
        [site("openBufferedReader", 113), site("parse", 80)]
    } else {
        [site("parse", 171), site("parse", 81)]
    };
    Ok(Failure(
        2,
        format!("Couldn't read file. Error was: {name} with exception: {message}"),
    )
    .with_java_trace(
        "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
        &lines,
    ))
}
fn openBufferedReader<'j>(env: &mut JNIEnv<'j>, path: &str) -> HtsResult<JObject<'j>> {
    let first = env.new_string(path)?;
    let rest = env.new_object_array(0, "java/lang/String", JObject::null())?;
    let nio = env
        .call_static_method(
            "java/nio/file/Paths",
            "get",
            "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&first).into(), (&rest).into()],
        )?
        .l()?;
    Ok(env
        .call_static_method(
            "java/nio/file/Files",
            "newBufferedReader",
            "(Ljava/nio/file/Path;)Ljava/io/BufferedReader;",
            &[(&nio).into()],
        )?
        .l()?)
}

pub fn parse(env: &mut JNIEnv, path: Option<&str>) -> HtsResult<Option<DragstrParams>> {
    let Some(name) = path else { return Ok(None) };
    env.with_local_frame(32, |env| -> HtsResult<_> {
        let reader = match openBufferedReader(env, name) {
            Ok(r) => r,
            Err(err) => return Err(readError(env, name, err, true)?),
        };
        match with_close(
            env,
            &reader,
            (site("parse", 82), site("parse", 80)),
            |env| parseReader(env, &reader, name),
        ) {
            Ok(p) => Ok(Some(p)),
            Err(err) => Err(readError(env, name, err, false)?),
        }
    })
}
fn readLine(env: &mut JNIEnv, reader: &JObject) -> HtsResult<Option<String>> {
    let obj = env
        .call_method(reader, "readLine", "()Ljava/lang/String;", &[])?
        .l()?;
    if obj.is_null() {
        return Ok(None);
    }
    let line = env.auto_local(JString::from(obj));
    let result = env.get_string(&line)?.into();
    Ok(Some(result))
}
fn split<'j>(env: &mut JNIEnv<'j>, line: &str) -> HtsResult<JObjectArray<'j>> {
    let value = env.new_string(line)?;
    let pattern = env.new_string(r"\s+")?;
    Ok(JObjectArray::from(
        env.call_method(
            value,
            "split",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[(&pattern).into()],
        )?
        .l()?,
    ))
}
fn parseReader(env: &mut JNIEnv, reader: &JObject, name: &str) -> HtsResult<DragstrParams> {
    let header = loop {
        let line = readLine(env, reader)?.ok_or_else(|| {
            bad(format!(
                "there is no content in the dragstr-params file {name}"
            ))
        })?;
        if !line.starts_with('#') {
            break line;
        }
    };
    let parts = split(env, &header)?;
    let mut repeats = Vec::new();
    for i in 0..env.get_array_length(&parts)? {
        let obj = env.get_object_array_element(&parts, i)?;
        let part = env.auto_local(obj);
        if env.call_method(&part, "isEmpty", "()Z", &[])?.z()? {
            continue;
        }
        match env.call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[(&*part).into()],
        ) {
            Ok(v) => repeats.push(v.i()?),
            Err(error) => {
                if exception_if(env, "java/lang/NumberFormatException")?.is_some() {
                    return Err(bad("bad format for an integer"));
                }
                return Err(error.into());
            }
        }
    }
    if repeats.iter().enumerate().any(|(i, x)| *x != i as i32 + 1) {
        return Err(bad(format!("the DRAGstr parameter file header line must contain integers starting at 1 {repeats:?}")));
    }
    let mut tables = HashMap::new();
    let first = readLine(env, reader)?.ok_or_else(|| bad("end of table list before expected"))?;
    let mut tableName = first.strip_suffix(':').unwrap_or(&first).to_owned();
    let mut lines = Vec::new();
    while let Some(line) = readLine(env, reader)? {
        if line.is_empty() {
            // Java line.charAt(line.length()-1) fails before flushing the preceding table.
            let blank = env.new_string("")?;
            env.call_method(blank, "charAt", "(I)C", &[(-1).into()])?;
        }
        if let Some(next) = line.strip_suffix(':') {
            tables.insert(tableName, linesToMatrix(env, &lines, repeats.len())?);
            tableName = next.to_owned();
            lines.clear();
        } else {
            lines.push(line)
        }
    }
    if tableName.is_empty() {
        return Err(bad("table with no name"));
    }
    tables.insert(tableName, linesToMatrix(env, &lines, repeats.len())?);
    let gop = mandatoryMatrix(&mut tables, GOP_TABLE_NAME)?;
    let gcp = mandatoryMatrix(&mut tables, GCP_TABLE_NAME)?;
    let api = mandatoryMatrix(&mut tables, API_TABLE_NAME)?;
    DragstrParams::of(
        gop.len() as i32,
        repeats.len() as i32,
        gop,
        gcp,
        api,
        name.to_owned(),
    )
}
fn mandatoryMatrix(tables: &mut HashMap<String, Matrix>, name: &str) -> HtsResult<Matrix> {
    tables
        .remove(name)
        .ok_or_else(|| bad(format!("missing matrix {name}")))
}
fn linesToMatrix(env: &mut JNIEnv, lines: &[String], expected: usize) -> HtsResult<Matrix> {
    let mut result = Vec::with_capacity(lines.len());
    for (i, line) in lines.iter().enumerate() {
        result.push(env.with_local_frame(12, |env| -> HtsResult<_> {
            let parts = split(env, line)?;
            let length = env.get_array_length(&parts)?;
            // The original checks the raw split length (possibly including a
            // leading empty field). Unfilled cells keep the Java array default.
            if (length as usize) < expected {
                return Err(bad("line has the wrong number of columns"));
            }
            let mut row = vec![0.; expected];
            let mut k = 0;
            for j in 0..length {
                let obj = env.get_object_array_element(&parts, j)?;
                let part = env.auto_local(JString::from(obj));
                if env.call_method(&part, "isEmpty", "()Z", &[])?.z()? {
                    continue;
                }
                if k >= expected {
                    return Err(bad("line has the wrong number of columns"));
                }
                let value = match env.call_static_method(
                    "java/lang/Double",
                    "parseDouble",
                    "(Ljava/lang/String;)D",
                    &[(&*part).into()],
                ) {
                    Ok(v) => v.d()?,
                    Err(error) => {
                        if exception_if(env, "java/lang/NumberFormatException")?.is_some() {
                            let token: String = env.get_string(&part)?.into();
                            return Err(bad(format!(
                                "score is not a valid Phred value ({},{}) == {token}",
                                i + 1,
                                j + 1
                            )));
                        }
                        return Err(error.into());
                    }
                };
                if !value.is_finite() || value < 0.0 {
                    return Err(site("linesToMatrix", 235)
                        .native(Failure(3, "java.lang.NullPointerException".into())));
                }
                row[k] = value;
                k += 1;
            }
            Ok(row)
        })?);
    }
    Ok(result)
}

pub fn print(
    env: &mut JNIEnv,
    params: &mut DragstrParams,
    path: &str,
    annotations: &[JObject],
) -> HtsResult<()> {
    env.with_local_frame(32, |env| -> HtsResult<()> {
        let stream = crate::gatk_path::getOutputStream(env, path)?;
        let writer = env.new_object(
            "java/io/PrintWriter",
            "(Ljava/io/OutputStream;)V",
            &[(&stream).into()],
        )?;
        with_close(
            env,
            &writer,
            (site("print", 92), site("print", 90)),
            |env| printWriter(env, params, &writer, annotations),
        )?;
        params.setName(path.to_owned());
        Ok(())
    })
}
fn println(env: &mut JNIEnv, writer: &JObject, line: &str) -> HtsResult<()> {
    let value = env.auto_local(env.new_string(line)?);
    env.call_method(
        writer,
        "println",
        "(Ljava/lang/String;)V",
        &[(&*value).into()],
    )?;
    Ok(())
}
fn printWriter(
    env: &mut JNIEnv,
    params: &DragstrParams,
    writer: &JObject,
    annotations: &[JObject],
) -> HtsResult<()> {
    const DIVIDER:&str="############################################################################################";
    println(env, writer, DIVIDER)?;
    println(env, writer, "# DragstrParams")?;
    println(env, writer, "# -------------------------")?;
    for pair in annotations.chunks(2) {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let name = if pair[0].is_null() {
                "null".to_owned()
            } else {
                text(env, &pair[0], "toString")?
            };
            let line = if let Some(value) = pair.get(1).filter(|v| !v.is_null()) {
                format!("# {name} = {}", text(env, value, "toString")?)
            } else {
                format!("# {name}")
            };
            println(env, writer, &line)
        })?;
    }
    println(env, writer, DIVIDER)?;
    printTables(env, params, writer)
}
fn printTables(env: &mut JNIEnv, params: &DragstrParams, writer: &JObject) -> HtsResult<()> {
    use std::fmt::Write;
    let mut line = String::with_capacity(LINE_BUILDER_BUFFER_SIZE);
    for j in 1..=params.maximumRepeats() {
        if j > 1 {
            line.push_str("  ")
        }
        write!(line, "{j:>5}").unwrap();
    }
    println(env, writer, &line)?;
    printTable(
        env,
        writer,
        &mut line,
        GOP_TABLE_NAME,
        params,
        DragstrParams::gop,
    )?;
    printTable(
        env,
        writer,
        &mut line,
        GCP_TABLE_NAME,
        params,
        DragstrParams::gcp,
    )?;
    printTable(
        env,
        writer,
        &mut line,
        API_TABLE_NAME,
        params,
        DragstrParams::api,
    )
}
fn printTable(
    env: &mut JNIEnv,
    writer: &JObject,
    line: &mut String,
    name: &str,
    params: &DragstrParams,
    value: fn(&DragstrParams, i32, i32) -> HtsResult<f64>,
) -> HtsResult<()> {
    use std::fmt::Write;
    println(env, writer, &format!("{name}:"))?;
    for i in 1..=params.maximumPeriod() {
        line.clear();
        for j in 1..=params.maximumRepeats() {
            if j > 1 {
                line.push_str("  ")
            }
            let formatted =
                crate::allele_specific_annotation_data::decimal(env, "%.2f", value(params, i, j)?)?;
            write!(line, "{formatted:>5}").unwrap();
        }
        println(env, writer, line)?;
    }
    Ok(())
}
