//! Translate a release SWAlignerNativeBinding result to an HTSJDK Cigar and alignment offset.
use super::{
    cigar, close_log, nano_time, throw_java, AlignmentResult, SmithWatermanAlignment, STRATEGY,
    STRATEGY_SIG,
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject, JObjectArray, JString},
    JNIEnv,
};
// HotSpot supplies helpful NPE messages for the original bytecode according to its runtime flag.
fn implicit_null<T>(
    env: &mut JNIEnv,
    message: &str,
    search_line: Option<i32>,
) -> AlignmentResult<T> {
    let class = env.find_class("com/sun/management/HotSpotDiagnosticMXBean")?;
    let bean = env
        .call_static_method(
            "java/lang/management/ManagementFactory",
            "getPlatformMXBean",
            "(Ljava/lang/Class;)Ljava/lang/management/PlatformManagedObject;",
            &[(&class).into()],
        )?
        .l()?;
    let key = env.new_string("ShowCodeDetailsInExceptionMessages")?;
    let option = env
        .call_method(
            bean,
            "getVMOption",
            "(Ljava/lang/String;)Lcom/sun/management/VMOption;",
            &[(&key).into()],
        )?
        .l()?;
    let value = env
        .call_method(option, "getValue", "()Ljava/lang/String;", &[])?
        .l()?;
    let detailed = env
        .call_static_method(
            "java/lang/Boolean",
            "parseBoolean",
            "(Ljava/lang/String;)Z",
            &[(&value).into()],
        )?
        .z()?;
    let empty = env.new_object("java/lang/NullPointerException", "()V", &[])?;
    // The JVM derives implicit NPE details from the faulting bytecode. Disabling
    // backtraces makes those details unavailable even when helpful messages are enabled.
    let trace = JObjectArray::from(
        env.call_method(
            &empty,
            "getStackTrace",
            "()[Ljava/lang/StackTraceElement;",
            &[],
        )?
        .l()?,
    );
    let thrown = if detailed && env.get_array_length(&trace)? > 0 {
        let message = env.new_string(message)?;
        env.new_object(
            "java/lang/NullPointerException",
            "(Ljava/lang/String;)V",
            &[(&message).into()],
        )?
    } else {
        empty
    };
    if let Some(line) = search_line {
        locate_search_failure(env, &thrown, line)?;
    }
    env.throw(jni::objects::JThrowable::from(thrown))?;
    Err(jni::errors::Error::JavaException.into())
}
/// Only our own freshly created null-input exception is mapped. External binding and logger
/// throwables propagate without inspection or calls to overridable Throwable methods.
fn locate_search_failure(env: &mut JNIEnv, thrown: &JObject, line: i32) -> jni::errors::Result<()> {
    let stack = JObjectArray::from(
        env.call_method(
            thrown,
            "getStackTrace",
            "()[Ljava/lang/StackTraceElement;",
            &[],
        )?
        .l()?,
    );
    if env.get_array_length(&stack)? == 0 {
        return Ok(());
    }
    let frame = env.get_object_array_element(&stack, 0)?;
    let method = JString::from(
        env.call_method(&frame, "getMethodName", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    if env.get_string(&method)?.to_bytes() != b"exactResult" {
        return Ok(());
    }
    let owner = JString::from(
        env.call_method(&frame, "getClassName", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    if env.get_string(&owner)?.to_bytes()
        != b"org.broadinstitute.hellbender.utils.smithwaterman.SWNativeAlignerWrapper"
    {
        return Ok(());
    }
    let owner = env.new_string("org.broadinstitute.hellbender.utils.Utils")?;
    let method = env.new_string("lastIndexOf")?;
    let file = env.new_string("Utils.java")?;
    let frame = env.new_object(
        "java/lang/StackTraceElement",
        "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",
        &[
            (&owner).into(),
            (&method).into(),
            (&file).into(),
            line.into(),
        ],
    )?;
    env.set_object_array_element(&stack, 0, frame)?;
    env.call_method(
        thrown,
        "setStackTrace",
        "([Ljava/lang/StackTraceElement;)V",
        &[(&stack).into()],
    )?;
    Ok(())
}

pub struct SWNativeAlignerWrapper {
    aligner: GlobalRef,
    total_compute_time: i64,
}
impl SWNativeAlignerWrapper {
    pub fn new(env: &mut JNIEnv, aligner: &JObject) -> AlignmentResult<Self> {
        Ok(Self {
            aligner: env.new_global_ref(aligner)?,
            total_compute_time: 0,
        })
    }
    pub fn align<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        reference: &JByteArray,
        alternate: &JByteArray,
        parameters: &JObject,
        strategy: &JObject,
    ) -> AlignmentResult<SmithWatermanAlignment<'j>> {
        self.align_into(
            env,
            reference,
            alternate,
            parameters,
            strategy,
            |_, alignment| Ok(alignment),
        )
    }

    /// Construct the language-specific result before recording the completed alignment.
    pub fn align_into<'j, T>(
        &mut self,
        env: &mut JNIEnv<'j>,
        reference: &JByteArray,
        alternate: &JByteArray,
        parameters: &JObject,
        strategy: &JObject,
        finish: impl FnOnce(&mut JNIEnv<'j>, SmithWatermanAlignment<'j>) -> AlignmentResult<T>,
    ) -> AlignmentResult<T> {
        let start = nano_time(env)?;
        if parameters.is_null() || strategy.is_null() {
            return throw_java(
                env,
                "java/lang/IllegalArgumentException",
                "Null object is not allowed here.",
            );
        }
        let exact = Self::exactAlignment(env, reference, alternate, strategy)?;
        let alignment = match exact {
            Some(a) => a,
            None => {
                const SIG:&str="([B[BLorg/broadinstitute/gatk/nativebindings/smithwaterman/SWParameters;Lorg/broadinstitute/gatk/nativebindings/smithwaterman/SWOverhangStrategy;)Lorg/broadinstitute/gatk/nativebindings/smithwaterman/SWNativeAlignerResult;";
                if self.binding().is_null() {
                    return implicit_null(env, "Cannot invoke \"org.broadinstitute.gatk.nativebindings.smithwaterman.SWAlignerNativeBinding.align(byte[], byte[], org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters, org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy)\" because \"this.aligner\" is null", None);
                }
                let result = env
                    .call_method(
                        &self.aligner,
                        "align",
                        SIG,
                        &[
                            reference.into(),
                            alternate.into(),
                            parameters.into(),
                            strategy.into(),
                        ],
                    )?
                    .l()?;
                if result.is_null() {
                    return implicit_null(
                        env,
                        "Cannot read field \"cigar\" because \"nativeResult\" is null",
                        None,
                    );
                }
                let text = env.get_field(&result, "cigar", "Ljava/lang/String;")?.l()?;
                // Decode the external text before accessing the alignment_offset field.
                let mut a = cigar(env, &text, 0)?;
                a.alignment_offset = env.get_field(result, "alignment_offset", "I")?.i()?;
                a
            }
        };
        let result = finish(env, alignment)?;
        self.total_compute_time = self
            .total_compute_time
            .wrapping_add(nano_time(env)?.wrapping_sub(start));
        Ok(result)
    }
    /// Original wrapper exact-result and input handling before the third-party virtual invocation.
    pub fn exactAlignment<'j>(
        env: &mut JNIEnv<'j>,
        reference: &JByteArray,
        alternate: &JByteArray,
        strategy: &JObject,
    ) -> AlignmentResult<Option<SmithWatermanAlignment<'j>>> {
        let soft = env
            .get_static_field(STRATEGY, "SOFTCLIP", STRATEGY_SIG)?
            .l()?;
        let ignore = env
            .get_static_field(STRATEGY, "IGNORE", STRATEGY_SIG)?
            .l()?;
        let mut exact = None;
        if env.is_same_object(strategy, soft)? || env.is_same_object(strategy, ignore)? {
            // GATK's Utils.lastIndexOf reads the query length before the reference length.
            if alternate.is_null() {
                return implicit_null(
                    env,
                    "Cannot read the array length because \"query\" is null",
                    Some(1125),
                );
            }
            if reference.is_null() {
                return implicit_null(
                    env,
                    "Cannot read the array length because \"reference\" is null",
                    Some(1128),
                );
            }
            let q = env.convert_byte_array(alternate)?;
            let r = env.convert_byte_array(reference)?;
            let found = if q.is_empty() {
                Some(r.len())
            } else {
                r.windows(q.len()).rposition(|chunk| chunk == q)
            };
            if let Some(index) = found {
                let operator = env
                    .get_static_field(
                        "htsjdk/samtools/CigarOperator",
                        "M",
                        "Lhtsjdk/samtools/CigarOperator;",
                    )?
                    .l()?;
                let el = env.new_object(
                    "htsjdk/samtools/CigarElement",
                    "(ILhtsjdk/samtools/CigarOperator;)V",
                    &[(q.len() as i32).into(), (&operator).into()],
                )?;
                let list = env
                    .call_static_method(
                        "java/util/Collections",
                        "singletonList",
                        "(Ljava/lang/Object;)Ljava/util/List;",
                        &[(&el).into()],
                    )?
                    .l()?;
                let cigar = env.new_object(
                    "htsjdk/samtools/Cigar",
                    "(Ljava/util/List;)V",
                    &[(&list).into()],
                )?;
                exact = Some(SmithWatermanAlignment {
                    cigar,
                    alignment_offset: index as i32,
                });
            }
        }
        Ok(exact)
    }

    pub fn binding(&self) -> &JObject<'static> {
        self.aligner.as_obj()
    }
    pub fn total_compute_time(&self) -> i64 {
        self.total_compute_time
    }
    pub fn close(&mut self, env: &mut JNIEnv) -> AlignmentResult<()> {
        Self::close_binding(env, self.binding(), self.total_compute_time)
    }
    pub fn close_binding(env: &mut JNIEnv, binding: &JObject, nanos: i64) -> AlignmentResult<()> {
        close_log(
            env,
            "Total compute time in native Smith-Waterman : %.2f sec",
            nanos,
        )?;
        if binding.is_null() {
            return implicit_null(env, "Cannot invoke \"org.broadinstitute.gatk.nativebindings.smithwaterman.SWAlignerNativeBinding.close()\" because \"this.aligner\" is null", None);
        }
        env.call_method(binding, "close", "()V", &[])?;
        Ok(())
    }
}
