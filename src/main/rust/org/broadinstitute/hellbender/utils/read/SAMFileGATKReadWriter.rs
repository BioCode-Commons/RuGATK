//! Add and close operations of SAMFileGATKReadWriter.
#![allow(non_snake_case)]
use crate::{
    java_stack_trace::{AtJavaSite, Site},
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};
use jni::{
    objects::{GlobalRef, JObject, JObjectArray, JMethodID},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

pub(crate) struct SAMFileGATKReadWriter {
    set_header: JMethodID,
    add: JMethodID,
    pub writer: GlobalRef,
    pub header: GlobalRef,
}
impl SAMFileGATKReadWriter {
    pub fn new<'j>(
        env: &mut JNIEnv<'j>,
        writer: JObject<'j>,
        header: JObject<'j>,
    ) -> HtsResult<Self> {
        Ok(Self {
            writer: env.new_global_ref(writer)?,
            header: env.new_global_ref(header)?,
            set_header: env.get_method_id("htsjdk/samtools/SAMRecord", "setHeaderStrict", "(Lhtsjdk/samtools/SAMFileHeader;)V")?,
            add: env.get_method_id("htsjdk/samtools/SAMFileWriter", "addAlignment", "(Lhtsjdk/samtools/SAMRecord;)V")?,
        })
    }
    pub fn addRead(&self, read: &mut ReadData) -> HtsResult<()> {
        // SAFETY: ReadData already wraps a SAMRecord.
        unsafe { self.addRecord::<false>(read.env, &read.obj) }
    }

    /// # Safety
    /// The caller must supply a non-null HTSJDK SAMRecord compatible with
    /// the SAMRecord class used by this writer's cached method IDs.
    pub(crate) unsafe fn addSAMRecord(&self, env: &mut JNIEnv, record: &JObject) -> HtsResult<()> {
        // SAFETY: the caller guarantees the same record type as the adapter.
        unsafe { self.addRecord::<true>(env, record) }
    }

    unsafe fn addRecord<const TRACE_CONVERSION: bool>(
        &self, env: &mut JNIEnv, record: &JObject,
    ) -> HtsResult<()> {
        // SAMRecordToGATKReadAdapter.convertToSAMRecord sets the output header first.
        // SAFETY: the cached void methods accept the live header and checked record respectively.
        let result = unsafe {
            let converted = env.call_method_unchecked(record, self.set_header, ReturnType::Primitive(Primitive::Void),
                &[jvalue { l: self.header.as_obj().as_raw() }]);
            if TRACE_CONVERSION {
                converted.at_pending(env, Site::new(
                    "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter",
                    "convertToSAMRecord", "SAMRecordToGATKReadAdapter.java", 815,
                )).at_pending(env, Site::new(
                    "org.broadinstitute.hellbender.utils.read.SAMFileGATKReadWriter",
                    "addRead", "SAMFileGATKReadWriter.java", 21,
                ))?;
            } else {
                converted?;
            }
            env.call_method_unchecked(self.writer.as_obj(), self.add, ReturnType::Primitive(Primitive::Void),
                &[jvalue { l: record.as_raw() }])
        };
        let Err(error) = result else { return Ok(()); };
        Err(writer_failure(env, error)).at_pending(
            env, Site::new("org.broadinstitute.hellbender.utils.read.SAMFileGATKReadWriter", "addRead", "SAMFileGATKReadWriter.java", 21)
        )
    }
    pub(crate) fn close_at(&self, env: &mut JNIEnv, caller: Site) -> HtsResult<()> {
        self.close(env)
            .at_pending(env, Site::new(
                "org.broadinstitute.hellbender.utils.read.SAMFileGATKReadWriter",
                "close", "SAMFileGATKReadWriter.java", 26,
            ))
            .at_pending(env, caller)
    }
    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        env.call_method(&self.writer, "close", "()V", &[])
            .map_err(|e| writer_failure(env, e))?;
        Ok(())
    }
}

/// HTSJDK rethrows exceptions from its writer thread on the submitting thread.
/// Their complete original Java call stack is already on the throwable.
fn writer_failure(env: &mut JNIEnv, error: jni::errors::Error) -> Failure {
    let mut from_worker = false;
    let inspected = crate::java_stack_trace::visit_pending(env, |env, throwable| {
        let frames = JObjectArray::from(
            env.call_method(
                throwable,
                "getStackTrace",
                "()[Ljava/lang/StackTraceElement;",
                &[],
            )?
            .l()?,
        );
        for i in 0..env.get_array_length(&frames)? {
            let frame = env.get_object_array_element(&frames, i)?;
            if crate::reference_types::text(env, &frame, "getClassName")?
                == "htsjdk.samtools.util.AbstractAsyncWriter$WriterRunnable"
                && crate::reference_types::text(env, &frame, "getMethodName")? == "run"
            {
                from_worker = true;
                break;
            }
        }
        Ok(())
    });
    if let Err(failure) = inspected {
        return failure;
    }
    if from_worker {
        crate::java_stack_trace::diagnostic(env, error.into(), &[])
    } else {
        error.into()
    }
}
