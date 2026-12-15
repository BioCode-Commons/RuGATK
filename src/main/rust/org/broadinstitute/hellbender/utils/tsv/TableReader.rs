//! TableReader's path constructor, metadata handling and record iteration.
#![allow(non_snake_case)]
use crate::reference_types::{exception_if, text, Failure, HtsResult};
use jni::{
    objects::{JObject, JObjectArray, JString},
    JNIEnv,
};
use std::collections::{HashMap, HashSet};

fn site(method: &'static str, line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.utils.tsv.TableReader",
        method,
        "TableReader.java",
        line,
    )
}
fn data_line_site(method: &'static str, line: i32) -> crate::java_stack_trace::Site {
    crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.utils.tsv.DataLine",
        method,
        "DataLine.java",
        line,
    )
}

/// Rust reads each record directly. Recover the active JVM's caller frames for TableReader.stream().collect()
/// only when reporting a failed record. A closed Scanner supplies Iterator's default forEachRemaining path.
pub(crate) fn collect_record_error(env: &mut JNIEnv, mut error: Failure) -> Failure {
    let render = |env: &mut JNIEnv| -> HtsResult<String> {
        let empty = env.new_string("")?;
        let iterator = env.new_object(
            "java/util/Scanner",
            "(Ljava/lang/String;)V",
            &[(&empty).into()],
        )?;
        env.call_method(&iterator, "close", "()V", &[])?;
        let spliterator = env
            .call_static_method(
                "java/util/Spliterators",
                "spliteratorUnknownSize",
                "(Ljava/util/Iterator;I)Ljava/util/Spliterator;",
                &[(&iterator).into(), 0.into()],
            )?
            .l()?;
        let stream = env
            .call_static_method(
                "java/util/stream/StreamSupport",
                "stream",
                "(Ljava/util/Spliterator;Z)Ljava/util/stream/Stream;",
                &[(&spliterator).into(), false.into()],
            )?
            .l()?;
        let collector = env
            .call_static_method(
                "java/util/stream/Collectors",
                "toList",
                "()Ljava/util/stream/Collector;",
                &[],
            )?
            .l()?;
        let _ = env.call_method(
            stream,
            "collect",
            "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
            &[(&collector).into()],
        );
        let Some(throwable) = exception_if(env, "java/lang/IllegalStateException")? else {
            return Ok(String::new());
        };
        let stack = JObjectArray::from(
            env.call_method(
                throwable,
                "getStackTrace",
                "()[Ljava/lang/StackTraceElement;",
                &[],
            )?
            .l()?,
        );
        let mut frames = String::new();
        for i in 0..env.get_array_length(&stack)? {
            let frame = env.get_object_array_element(&stack, i)?;
            if !frames.is_empty() || text(env, &frame, "getClassName")? == "java.util.Iterator" {
                frames.push_str("\n\tat ");
                frames.push_str(&text(env, &frame, "toString")?);
                if text(env, &frame, "getClassName")? == "java.util.stream.ReferencePipeline" && text(env,&frame,"getMethodName")? == "collect" {break;}
            }
        }
        Ok(frames)
    };
    let Ok(jdk_frames) = env.with_local_frame(40, render) else {
        return error;
    };
    let trace = if error.0 == 3 {
        &mut error.1
    } else if let Some(trace) = error.2.as_mut() {
        trace
    } else {
        return error;
    };
    let mut prefix = site("fetchNextRecord", 364).native(Failure(3, std::mem::take(trace)));
    prefix = crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.utils.tsv.TableReader$1",
        "hasNext",
        "TableReader.java",
        472,
    )
    .native(prefix);
    prefix.1.push_str(&jdk_frames);
    *trace = site("toList", 532).native(prefix).1;
    error
}

pub(crate) struct TableReader<'j> {
    reader: JObject<'j>,
    csvReader: JObject<'j>,
    source: String,
    pub(crate) metadata: HashMap<String, String>,
    columns: Vec<String>,
    commentPrefix: char,
}
pub(crate) struct DataRow<'a> {
    fields: Vec<String>,
    table: &'a TableReader<'a>,
}
impl DataRow<'_> {
    pub(crate) fn get(&self, column: &str) -> HtsResult<&str> {
        let index = self
            .table
            .columns
            .iter()
            .position(|c| c == column)
            .ok_or_else(|| {
                Failure(
                    3,
                    format!(
                        "java.lang.IllegalArgumentException: there is no such column: {column}"
                    ),
                )
            })?;
        Ok(&self.fields[index])
    }
    pub(crate) fn get_enum(&self, column: &str) -> HtsResult<&str> {
        self.get(column).map_err(|e| {
            e.at_runtime(&[
                data_line_site("columnIndex", 483),
                data_line_site("get", 452),
                data_line_site("get", 581),
            ])
        })
    }
    pub(crate) fn getInt_enum(&self, env: &mut JNIEnv, column: &str) -> HtsResult<i32> {
        self.getInt(env, column).map_err(|e| {
            if e.0 == 2 {
                e.with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    &[
                        site("formatException", 237),
                        data_line_site("getInt", 338),
                        data_line_site("getInt", 500),
                        data_line_site("getInt", 601),
                    ],
                )
            } else {
                e.at_runtime(&[
                    data_line_site("columnIndex", 483),
                    data_line_site("getInt", 500),
                    data_line_site("getInt", 601),
                ])
            }
        })
    }
    pub(crate) fn getDouble_enum(&self, env: &mut JNIEnv, column: &str) -> HtsResult<f64> {
        self.getDouble(env, column).map_err(|e| {
            if e.0 == 2 {
                e.with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    &[
                        site("formatException", 237),
                        data_line_site("getDouble", 438),
                        data_line_site("getDouble", 416),
                        data_line_site("getDouble", 561),
                        data_line_site("getDouble", 621),
                    ],
                )
            } else {
                e.at_runtime(&[
                    data_line_site("columnIndex", 483),
                    data_line_site("getDouble", 561),
                    data_line_site("getDouble", 621),
                ])
            }
        })
    }
    fn number<T>(
        &self,
        env: &mut JNIEnv,
        column: &str,
        parse: impl FnOnce(&mut JNIEnv, &JString) -> jni::errors::Result<T>,
    ) -> HtsResult<T> {
        let value = self.get(column)?;
        let s = env.new_string(value)?;
        match parse(env, &s) {
            Ok(n) => Ok(n),
            Err(_) if exception_if(env, "java/lang/NumberFormatException")?.is_some() => {
                Err(self.table.formatException(
                    env,
                    &format!("expected int value for column {column} but found {value}"),
                )?)
            }
            Err(e) => Err(e.into()),
        }
    }
    pub(crate) fn getInt(&self, env: &mut JNIEnv, column: &str) -> HtsResult<i32> {
        self.number(env, column, |env, s| {
            env.call_static_method(
                "java/lang/Integer",
                "parseInt",
                "(Ljava/lang/String;)I",
                &[s.into()],
            )?
            .i()
        })
    }
    pub(crate) fn getDouble(&self, env: &mut JNIEnv, column: &str) -> HtsResult<f64> {
        self.number(env, column, |env, s| {
            env.call_static_method(
                "java/lang/Double",
                "parseDouble",
                "(Ljava/lang/String;)D",
                &[s.into()],
            )?
            .d()
        })
    }
}
impl<'j> TableReader<'j> {
    pub(crate) fn new(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<Self> {
        Self::withCommentPrefix(env, path, '#')
    }

    pub(crate) fn columns(&self) -> &[String] {
        &self.columns
    }

    pub(crate) fn getSource(&self) -> &str {
        &self.source
    }

    pub(crate) fn makeZippedInputStream(env: &mut JNIEnv<'j>, stream: &JObject) -> HtsResult<JObject<'j>> {
        let bgzf = "htsjdk/samtools/util/BlockCompressedInputStream";
        let is_bgzf = env
            .call_static_method(
                bgzf,
                "isValidFile",
                "(Ljava/io/InputStream;)Z",
                &[stream.into()],
            )?
            .z()?;
        let zipped = env.new_object(
            if is_bgzf {
                bgzf
            } else {
                "java/util/zip/GZIPInputStream"
            },
            "(Ljava/io/InputStream;)V",
            &[stream.into()],
        )?;
        Ok(zipped)
    }

    pub(crate) fn withCommentPrefix(env: &mut JNIEnv<'j>, path: &JObject, commentPrefix: char) -> HtsResult<Self> {
        let source = text(env, path, "toString")?;
        let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
        let stream = env
            .call_static_method(
                "java/nio/file/Files",
                "newInputStream",
                "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
                &[path.into(), (&options).into()],
            )?
            .l()?;
        let mut stream = env.new_object(
            "java/io/BufferedInputStream",
            "(Ljava/io/InputStream;)V",
            &[(&stream).into()],
        )?;
        if source.ends_with(".gz") {
            stream = Self::makeZippedInputStream(env, &stream)?;
        }
        let chars = env.new_object(
            "java/io/InputStreamReader",
            "(Ljava/io/InputStream;)V",
            &[(&stream).into()],
        )?;
        let reader = env.new_object(
            "java/io/LineNumberReader",
            "(Ljava/io/Reader;)V",
            &[(&chars).into()],
        )?;
        let csvReader = env.new_object(
            "com/opencsv/CSVReader",
            "(Ljava/io/Reader;CCC)V",
            &[
                (&reader).into(),
                (b'\t' as u16).into(),
                (b'"' as u16).into(),
                (b'\\' as u16).into(),
            ],
        )?;
        let mut table = Self {
            source,
            reader,
            csvReader,
            metadata: HashMap::new(),
            columns: vec![],
            commentPrefix,
        };
        table
            .findAndProcessHeaderLine(env)
            .map_err(|mut error| {
                let frames = [site("<init>",196), site("<init>",160)];
                if let Some(trace) = error.2.as_mut() {
                    *trace=frames.iter().fold(Failure(3,std::mem::take(trace)),|e,s|s.native(e)).1;
                }
                error.at_runtime(&frames)
            })?;
        Ok(table)
    }
    fn formatException(&self, env: &mut JNIEnv, msg: &str) -> HtsResult<Failure> {
        let n = env
            .call_method(&self.reader, "getLineNumber", "()I", &[])?
            .i()?;
        Ok(Failure(
            2,
            format!(
                "Bad input: format error in '{}' at line {n}: {msg}",
                self.source
            ),
        ))
    }
    fn skipCommentLines(&mut self, env: &mut JNIEnv) -> HtsResult<Option<Vec<String>>> {
        loop {
            let row = env.with_local_frame(20, |env| -> HtsResult<_> {
                let array = env
                    .call_method(&self.csvReader, "readNext", "()[Ljava/lang/String;", &[])?
                    .l()?;
                if array.is_null() {
                    return Ok(None);
                }
                let array = JObjectArray::from(array);
                let n = env.get_array_length(&array)?;
                let mut fields = Vec::with_capacity(n as usize);
                for i in 0..n {
                    let s = JString::from(env.get_object_array_element(&array, i)?);
                    let s = env.auto_local(s);
                    fields.push(String::from(env.get_string(&s)?));
                }
                Ok(Some(fields))
            })?;
            let Some(fields) = row else { return Ok(None) };
            if !fields.first().is_some_and(|s| s.starts_with(self.commentPrefix)) {
                return Ok(Some(fields));
            }
            if let Some(value) = fields.join("\t")[self.commentPrefix.len_utf8()..].strip_prefix("<METADATA>") {
                let mut parts: Vec<_> = value.split('=').collect();
                if !value.is_empty() {
                    while parts.last() == Some(&"") {
                        parts.pop();
                    }
                }
                if parts.len() < 2 {
                    return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",parts.len(),parts.len())).at_runtime(&[site("processCommentLine",397),site("processCommentLine",379)]));
                }
                self.metadata.insert(parts[0].into(), parts[1].into());
            }
        }
    }
    fn findAndProcessHeaderLine(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let Some(columns) = self.skipCommentLines(env).map_err(|e| {
            e.at_runtime(&[
                site("skipCommentLines", 431),
                site("findAndProcessHeaderLine", 207),
            ])
        })?
        else {
            return Err(self.formatException(env, "premature end of table: header line not found")?
                .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    &[site("formatException",237),site("findAndProcessHeaderLine",209)]));
        };
        if columns.is_empty() {
            return Err(Failure(
                2,
                "Bad input: there must be at least one column".into(),
            ));
        }
        let mut seen = HashSet::new();
        for column in &columns {
            if !seen.insert(column) {
                return Err(Failure(
                    2,
                    format!("Bad input: more than one column have the same name: {column}"),
                ));
            }
        }
        if columns[0].starts_with(crate::table_utils::COMMENT_PREFIX) {
            return Err(Failure(2, "Bad input: the first column name cannot start with the comment prefix".into())
                .with_java_trace(crate::user_exception::BAD_INPUT, &[
                    crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.utils.tsv.TableColumnCollection", "checkNames", "TableColumnCollection.java", 342),
                    site("findAndProcessHeaderLine", 211),
                ]));
        }
        self.columns = columns;
        Ok(())
    }
    pub(crate) fn toList<T>(
        &mut self,
        env: &mut JNIEnv,
        createRecord: impl Fn(&mut JNIEnv, DataRow) -> HtsResult<T>,
    ) -> HtsResult<Vec<T>> {
        let mut records = Vec::new();
        while let Some(fields) = self.skipCommentLines(env)? {
            if fields == self.columns {
                continue;
            }
            if fields.len() != self.columns.len() {
                return Err(self.formatException(
                    env,
                    &format!(
                        "mismatch between number of values in line ({}) and number of columns ({})",
                        fields.len(),
                        self.columns.len()
                    ),
                )?);
            }
            records.push(env.with_local_frame(20, |env| {
                createRecord(
                    env,
                    DataRow {
                        fields,
                        table: self,
                    },
                )
            })?);
        }
        Ok(records)
    }
    pub(crate) fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        env.call_method(&self.csvReader, "close", "()V", &[])?;
        Ok(())
    }
}
