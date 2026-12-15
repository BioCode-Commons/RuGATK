//! SAM-header TSV input and output for copy-number records.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_metadata_utils::fromHeader,
    data_line::DataLine,
    reference_types::{exception_if, text, Failure, HtsResult},
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    table_column_collection::TableColumnCollection,
    table_reader::{DataRow, TableReader},
    table_utils::checkMandatoryColumns,
    table_writer::TableWriter,
};
use jni::{objects::JObject, JNIEnv};

use crate::java_stack_trace::{diagnostic, Site};

fn site(method: &'static str, line: i32) -> Site {
    Site::new("org.broadinstitute.hellbender.tools.copynumber.formats.collections.AbstractRecordCollection",method,"AbstractRecordCollection.java",line)
}

pub(crate) fn propagate(mut error: Failure, frames: &[Site]) -> Failure {
    if let Some(trace) = error.2.take() {
        error.2 = Some(
            frames
                .iter()
                .fold(Failure(error.0, trace), |e, s| s.native(e))
                .1,
        );
    }
    error.at_runtime(frames)
}

// As in Java try-with-resources, a close error must not replace a prior exception.
fn finish<T>(
    env: &mut JNIEnv,
    body: HtsResult<T>,
    close: impl FnOnce(&mut JNIEnv) -> HtsResult<()>,
) -> HtsResult<T> {
    let primary = if env.exception_check()? {
        let thrown = env.exception_occurred()?;
        env.exception_clear()?;
        Some(thrown)
    } else {
        None
    };
    let closed = close(env);
    if body.is_err() && env.exception_check()? {
        let error = env.exception_occurred()?;
        env.exception_clear()?;
        if let Some(original) = &primary {
            env.call_method(
                original,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&error).into()],
            )?;
        }
    }
    if let Some(thrown) = primary {
        env.throw(thrown)?;
    }
    let result = body?;
    closed?;
    Ok(result)
}

fn ioError(
    env: &mut JNIEnv,
    file: &JObject,
    writeLine: Option<i32>,
    error: Failure,
) -> HtsResult<Failure> {
    let mut exception = exception_if(env, "java/io/IOException")?;
    if exception.is_none() && writeLine.is_none() {
        exception = exception_if(env, "java/io/UncheckedIOException")?;
    }
    let Some(exception) = exception else {
        return Ok(error);
    };
    let name = text(env, file, "getAbsolutePath")?;
    let msg = env
        .call_method(&exception, "getMessage", "()Ljava/lang/String;", &[])?
        .l()?;
    let message = if msg.is_null() {
        let class = env.get_object_class(&exception)?;
        text(env, &class, "getName")?
    } else {
        String::from(env.get_string(&jni::objects::JString::from(msg))?)
    };
    let (class, caller, reason) = if let Some(line) = writeLine {
        (
            crate::user_exception::COULD_NOT_CREATE_OUTPUT_FILE,
            site("write", if line < 128 { 126 } else { 131 }),
            format!("Couldn't write file {name} because exception {message}"),
        )
    } else {
        (
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
            site("<init>", 93),
            format!("Couldn't read file. Error was: {name} with exception: {message}"),
        )
    };
    let mut failure = Failure(2, reason).with_java_trace(class, &[caller]);
    env.throw(jni::objects::JThrowable::from(exception))?;
    let frames = writeLine
        .map(|line| site("write", line))
        .into_iter()
        .collect::<Vec<_>>();
    let cause = diagnostic(env, error, &frames);
    if let Some(trace) = failure.2.as_mut() {
        trace.push_str("\nCaused by: ");
        trace.push_str(&cause.1);
    }
    Ok(failure)
}

// The header is decoded from a separate stream, just as RecordCollectionReader.getHeader does.
fn getHeader<'j>(env: &mut JNIEnv<'j>, source: &str) -> HtsResult<JObject<'j>> {
    let name = env.new_string(source)?;
    let mut input = env.new_object(
        "java/io/FileInputStream",
        "(Ljava/lang/String;)V",
        &[(&name).into()],
    )?;
    if env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "hasBlockCompressedExtension",
            "(Ljava/lang/String;)Z",
            &[(&name).into()],
        )?
        .z()?
    {
        let buffered = env.new_object(
            "java/io/BufferedInputStream",
            "(Ljava/io/InputStream;)V",
            &[(&input).into()],
        )?;
        input = TableReader::makeZippedInputStream(env, &buffered)?;
    }
    let reader = env.new_object(
        "htsjdk/samtools/util/BufferedLineReader",
        "(Ljava/io/InputStream;)V",
        &[(&input).into()],
    )?;
    let body = (|| {
        let codec = env.new_object("htsjdk/samtools/SAMTextHeaderCodec", "()V", &[])?;
        Ok(env.call_method(codec,"decode","(Lhtsjdk/samtools/util/LineReader;Ljava/lang/String;)Lhtsjdk/samtools/SAMFileHeader;",&[(&reader).into(),(&name).into()])?.l()?)
    })();
    finish(env, body, |e| {
        e.call_method(&reader, "close", "()V", &[])?;
        Ok(())
    })
}

pub(crate) fn read<T>(
    env: &mut JNIEnv,
    file: &JObject,
    columns: &[&str],
    decode: impl Fn(&mut JNIEnv, DataRow) -> HtsResult<T>,
) -> HtsResult<(SimpleSampleLocatableMetadata, Vec<T>)> {
    crate::io_utils::canReadFile(env, file).map_err(|e| propagate(e, &[site("<init>", 82)]))?;
    let result = env.with_local_frame(32, |env| -> HtsResult<_> {
        let path = env
            .call_method(file, "toPath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let mut reader = TableReader::withCommentPrefix(env, &path, '@').map_err(|e|propagate(e,&[
            Site::new("org.broadinstitute.hellbender.tools.copynumber.formats.collections.AbstractRecordCollection$RecordCollectionReader","<init>","AbstractRecordCollection.java",180),
            site("<init>",88),
        ]))?;
        let body = (|| {
            let header = getHeader(env, reader.getSource())?;
            let metadata = fromHeader(env, &header).map_err(|e|e.at_runtime(&[site("<init>",89)]))?;
            let names = reader
                .columns()
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            checkMandatoryColumns(
                env,
                &TableColumnCollection::new(&names)?,
                &TableColumnCollection::new(columns)?,
                |m| Failure(2, format!("Bad input: {m}")).with_java_trace(crate::user_exception::BAD_INPUT,&[
                    Site::new("org.broadinstitute.hellbender.utils.tsv.TableUtils","checkMandatoryColumns","TableUtils.java",247),
                    site("<init>",90),
                ]),
            )?;
            Ok((metadata, reader.toList(env, decode)?))
        })();
        finish(env, body, |e| reader.close(e))
    });
    match result {
        Ok(value) => Ok(value),
        Err(e) => Err(ioError(env, file, None, e)?),
    }
}

pub(crate) fn write<T>(
    env: &mut JNIEnv,
    file: &JObject,
    metadata: &SimpleSampleLocatableMetadata,
    records: &[T],
    columns: &'static [&'static str],
    encode: impl Fn(&T, &mut DataLine) -> HtsResult<()>,
) -> HtsResult<()> {
    if file.is_null() {
        return Err(illegalArgument("Null object is not allowed here."));
    }
    let mut writeLine = 123;
    let result = env.with_local_frame(24, |env| -> HtsResult<()> {
        let out = env.new_object("java/io/FileWriter", "(Ljava/io/File;)V", &[file.into()])?;
        writeLine = 124;
        let body = (|| {
            let header = metadata.toHeader(env)?;
            let sam = env
                .call_method(header, "getSAMString", "()Ljava/lang/String;", &[])?
                .l()?;
            env.call_method(&out, "write", "(Ljava/lang/String;)V", &[(&sam).into()])?;
            Ok(())
        })();
        finish(env, body, |e| {
            e.call_method(out, "close", "()V", &[])?;
            Ok(())
        })?;
        writeLine = 128;
        let append = env.new_object(
            "java/io/FileWriter",
            "(Ljava/io/File;Z)V",
            &[file.into(), true.into()],
        )?;
        let mut writer = TableWriter::fromWriter(env, &append)?;
        writeLine = 129;
        let body = records.iter().try_for_each(|record| {
            env.with_local_frame(8, |env| {
                writer.writeRecord(env, columns, |_, line| encode(record, line))
            })
        });
        finish(env, body, |e| writer.close(e, columns))
    });
    match result {
        Ok(()) => Ok(()),
        Err(e) => Err(ioError(env, file, Some(writeLine), e)?),
    }
}
