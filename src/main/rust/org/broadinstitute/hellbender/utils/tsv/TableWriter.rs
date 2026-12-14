//! GATK table writer using the original OpenCSV implementation and JDK output encoding.
#![allow(non_snake_case)]
use crate::{data_line::DataLine, reference_types::HtsResult};
use jni::{objects::JObject, JNIEnv};

pub(crate) struct TableWriter<'j> {
    writer: JObject<'j>,
    header_written: bool,
}
impl<'j> TableWriter<'j> {
    pub(crate) fn new(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<Self> {
        let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
        let stream = env
            .call_static_method(
                "java/nio/file/Files",
                "newOutputStream",
                "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/OutputStream;",
                &[path.into(), (&options).into()],
            )?
            .l()?;
        let output = env.new_object(
            "java/io/OutputStreamWriter",
            "(Ljava/io/OutputStream;)V",
            &[(&stream).into()],
        )?;
        Self::fromWriter(env, &output)
    }
    pub(crate) fn fromWriter(env: &mut JNIEnv<'j>, output: &JObject) -> HtsResult<Self> {
        let writer = env.new_object(
            "com/opencsv/CSVWriter",
            "(Ljava/io/Writer;CCC)V",
            &[
                output.into(),
                (b'\t' as u16).into(),
                (b'"' as u16).into(),
                (b'\\' as u16).into(),
            ],
        )?;
        Ok(Self {
            writer,
            header_written: false,
        })
    }
    fn writeNext(&self, env: &mut JNIEnv, fields: &[&str]) -> HtsResult<()> {
        let array =
            env.new_object_array(fields.len() as i32, "java/lang/String", JObject::null())?;
        for (i, field) in fields.iter().enumerate() {
            let value = env.new_string(field)?;
            env.set_object_array_element(&array, i as i32, &value)?;
            env.delete_local_ref(value)?;
        }
        env.call_method(
            &self.writer,
            "writeNext",
            "([Ljava/lang/String;Z)V",
            &[(&array).into(), false.into()],
        )?;
        Ok(())
    }
    pub(crate) fn writeComment(&self, env: &mut JNIEnv, comment: &str) -> HtsResult<()> {
        self.writeNext(env, &[&format!("#{comment}")])
    }
    pub(crate) fn writeMetadata(&self, env: &mut JNIEnv, key: &str, value: &str) -> HtsResult<()> {
        if self.header_written {
            return Err(crate::reference_types::Failure(
                3,
                "java.lang.IllegalArgumentException: Metadata must precede the header.".into(),
            ));
        }
        self.writeComment(env, &format!("<METADATA>{key}={value}"))
    }
    pub(crate) fn writeHeaderIfApplies(
        &mut self,
        env: &mut JNIEnv,
        columns: &[&str],
    ) -> HtsResult<()> {
        if !self.header_written {
            self.writeNext(env, columns)?;
            self.header_written = true;
        }
        Ok(())
    }
    pub(crate) fn writeRecord(
        &mut self,
        env: &mut JNIEnv,
        columns: &[&str],
        compose: impl FnOnce(&mut JNIEnv, &mut DataLine) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.writeHeaderIfApplies(env, columns)?;
        let mut line = DataLine::new(columns);
        compose(env, &mut line)?;
        self.writeNext(env, &line.unpack()?)
    }
    pub(crate) fn flush(&mut self, env: &mut JNIEnv, columns: &[&str]) -> HtsResult<()> {
        self.writeHeaderIfApplies(env, columns)?;
        env.call_method(&self.writer, "flush", "()V", &[])?;
        Ok(())
    }
    pub(crate) fn close(&mut self, env: &mut JNIEnv, columns: &[&str]) -> HtsResult<()> {
        self.writeHeaderIfApplies(env, columns)?;
        env.call_method(&self.writer, "close", "()V", &[])?;
        Ok(())
    }
}
