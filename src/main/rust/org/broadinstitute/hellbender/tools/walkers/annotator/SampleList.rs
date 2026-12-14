//! Names of samples carrying a called non-reference genotype, in HTSJDK sample order.
#![allow(non_snake_case)]
use crate::annotation_values::{
    empty_map, for_each_genotype_iterator, require_variant, string_key,
};
use crate::gatk_vcf_constants::SAMPLE_LIST_KEY;
use jni::{
    errors::Result,
    objects::{JClass, JObject},
    signature::{Primitive, ReturnType},
    JNIEnv,
};

pub fn getKeyNames<'a>(env: &mut JNIEnv<'a>) -> Result<JObject<'a>> {
    let name = string_key(env, SAMPLE_LIST_KEY)?;
    env.call_static_method(
        "java/util/Collections",
        "singletonList",
        "(Ljava/lang/Object;)Ljava/util/List;",
        &[(&name).into()],
    )?
    .l()
}

pub fn annotate<'a>(env: &mut JNIEnv<'a>, variant: &JObject) -> Result<JObject<'a>> {
    require_variant(env, variant)?;
    if at_site(env, 34, |env| {
        env.call_method(variant, "isMonomorphicInSamples", "()Z", &[])?
            .z()
    })? || !at_site(env, 34, |env| {
        env.call_method(variant, "hasGenotypes", "()Z", &[])?.z()
    })? {
        return empty_map(env);
    }
    let iter = at_site(env, 39, |env| {
        let ordered = env
            .call_method(
                variant,
                "getGenotypesOrderedByName",
                "()Ljava/lang/Iterable;",
                &[],
            )?
            .l()?;
        if ordered.is_null() {
            return null_reference(
                env,
                r#"Cannot invoke "java.lang.Iterable.iterator()" because the return value of "htsjdk.variant.variantcontext.VariantContext.getGenotypesOrderedByName()" is null"#,
            );
        }
        let iter = env
            .call_method(&ordered, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        if iter.is_null() {
            return null_reference(
                env,
                r#"Cannot invoke "java.util.Iterator.hasNext()" because "<local5>" is null"#,
            );
        }
        Ok(iter)
    })?;
    let class = env.find_class("htsjdk/variant/variantcontext/Genotype")?;
    let called = env.get_method_id(&class, "isCalled", "()Z")?;
    let hom_ref = env.get_method_id(&class, "isHomRef", "()Z")?;
    let sample_name = env.get_method_id(&class, "getSampleName", "()Ljava/lang/String;")?;
    let mut names = SampleNames {
        bytes: Vec::new(),
        called,
        hom_ref,
        sample_name,
        line: 39,
    };
    // One-sample VCFs do not need a consumer. Visit a prefix using the same
    // iterator, stopping immediately after the second element without peeking.
    let mut seen = 0;
    let prefix = for_each_genotype_iterator(env, &iter, |e, g| {
        names.checked_visit(e, g, &class)?;
        seen += 1;
        Ok(seen < 2)
    });
    if prefix.is_err() {
        restore_loop_site(env, names.line);
    }
    if !prefix? {
        if env.is_instance_of(
            &iter,
            "htsjdk/variant/variantcontext/GenotypesContext$InOrderIterator",
        )? {
            // Only this final HTSJDK iterator is known to inherit Iterator's
            // default hasNext/next traversal. A caller's own implementation may
            // override forEachRemaining, so the generic path keeps the original loop.
            let sink_class = consumer_class(env)?;
            let sink = env.new_object(sink_class, "()V", &[])?;
            let prior = ACTIVE.replace(Some(names));
            let r = env.call_method(
                &iter,
                "forEachRemaining",
                "(Ljava/util/function/Consumer;)V",
                &[(&sink).into()],
            );
            names = ACTIVE
                .replace(prior)
                .expect("synchronous Genotype consumer state");
            if r.is_err() {
                restore_loop_site(env, names.line);
            }
            r?;
        } else {
            let r = for_each_genotype_iterator(env, &iter, |e, g| {
                names.checked_visit(e, g, &class)?;
                Ok(true)
            });
            if r.is_err() {
                restore_loop_site(env, names.line);
            }
            r?;
        }
    }
    let mut sample_names = names.bytes;

    if sample_names.is_empty() {
        return empty_map(env);
    }
    let name = string_key(env, SAMPLE_LIST_KEY)?;
    sample_names.push(0);
    // NewStringUTF accepts the same modified UTF-8 that GetStringUTFChars
    // returned. Concatenation and the inserted ASCII delimiter preserve it.
    let value = unsafe {
        let raw = env.get_raw();
        let string = ((**raw).NewStringUTF.unwrap())(raw, sample_names.as_ptr().cast());
        if string.is_null() {
            return Err(jni::errors::Error::JavaException);
        }
        jni::objects::JString::from_raw(string)
    };
    env.call_static_method(
        "java/util/Collections",
        "singletonMap",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
        &[(&name).into(), (&value).into()],
    )?
    .l()
}

struct SampleNames {
    line: i32,
    bytes: Vec<u8>,
    called: jni::objects::JMethodID,
    hom_ref: jni::objects::JMethodID,
    sample_name: jni::objects::JMethodID,
}
impl SampleNames {
    fn checked_visit(
        &mut self,
        env: &mut JNIEnv,
        genotype: &JObject,
        class: &JClass,
    ) -> Result<()> {
        if !genotype.is_null() && !env.is_instance_of(genotype, class)? {
            let adapter = consumer_class(env)?;
            env.call_static_method(adapter, "cast", "(Ljava/lang/Object;)V", &[genotype.into()])?;
        }
        self.visit(env, genotype)
    }
    fn visit(&mut self, env: &mut JNIEnv, genotype: &JObject) -> Result<()> {
        if genotype.is_null() {
            self.line = 40;
            return null_reference(
                env,
                r#"Cannot invoke "htsjdk.variant.variantcontext.Genotype.isCalled()" because "genotype" is null"#,
            );
        }
        // The generic iterator checks the receiver; the final HTSJDK
        // InOrderIterator.next() has a covariant Genotype return type.
        self.line = 40;
        let boolean = ReturnType::Primitive(Primitive::Boolean);
        let include = unsafe {
            env.call_method_unchecked(genotype, self.called, boolean.clone(), &[])?
                .z()?
                && !env
                    .call_method_unchecked(genotype, self.hom_ref, boolean, &[])?
                    .z()?
        };
        if include {
            if !self.bytes.is_empty() {
                self.bytes.push(b',');
            }
            self.line = 44;
            let name = unsafe {
                env.call_method_unchecked(genotype, self.sample_name, ReturnType::Object, &[])?
                    .l()?
            };
            if name.is_null() {
                self.bytes.extend_from_slice(b"null");
            } else {
                let name = env.auto_local(jni::objects::JString::from(name));
                // getSampleName's result is a java.lang.String. Preserve its
                // modified UTF-8 bytes, including encoded NULs and surrogates.
                let chars = unsafe { env.get_string_unchecked(&name)? };
                self.bytes.extend_from_slice(chars.to_bytes());
            }
        }
        self.line = 39;
        Ok(())
    }
}
const CONSUMER: &str = "org/biocodecommons/rugatk/bridge/NativeOrderedGenotypeConsumer";
thread_local! {static ACTIVE:std::cell::RefCell<Option<SampleNames>>=const{std::cell::RefCell::new(None)};}
extern "system" fn accept(mut env: JNIEnv, _this: JObject, genotype: JObject) {
    // Reentrant calls can install their own state while the current state is local.
    let Some(mut names) = ACTIVE.take() else {
        let _ = env.throw_new("java/lang/IllegalStateException", "unbound consumer");
        return;
    };
    if let Err(error) = names.visit(&mut env, &genotype) {
        if !env.exception_check().unwrap_or(true) {
            let _ = env.throw_new("java/lang/IllegalStateException", error.to_string());
        }
    }
    ACTIVE.set(Some(names));
}
fn consumer_class<'a>(env: &mut JNIEnv<'a>) -> Result<JClass<'a>> {
    static INSTALL: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = INSTALL
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let class = match env.find_class(CONSUMER) {
        Ok(c) => c,
        Err(error) => {
            if !env.exception_check()? {
                return Err(error);
            }
            let missing = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&missing, "java/lang/NoClassDefFoundError")? {
                env.throw(missing)?;
                return Err(error);
            }
            let loader = env
                .call_static_method(
                    "java/lang/ClassLoader",
                    "getSystemClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            let c = env.define_class(
                CONSUMER,
                &loader,
                include_bytes!(concat!(
                    env!("OUT_DIR"),
                    "/NativeOrderedGenotypeConsumer.class"
                )),
            )?;
            env.register_native_methods(
                &c,
                &[jni::NativeMethod {
                    name: "accept".into(),
                    sig: "(Ljava/lang/Object;)V".into(),
                    fn_ptr: accept as *mut std::ffi::c_void,
                }],
            )?;
            c
        }
    };
    Ok(class)
}

fn null_reference<T>(env: &mut JNIEnv, detail: &str) -> Result<T> {
    let class = consumer_class(env)?;
    let _ = env.call_static_method(class, "nullReference", "()V", &[]);
    let thrown = env.exception_occurred()?;
    if thrown.is_null() {
        return Err(jni::errors::Error::JavaException);
    }
    env.exception_clear()?;
    if env.is_instance_of(&thrown, "java/lang/NullPointerException")?
        && !env
            .call_method(&thrown, "getMessage", "()Ljava/lang/String;", &[])?
            .l()?
            .is_null()
    {
        env.throw_new("java/lang/NullPointerException", detail)?;
    } else {
        env.throw(thrown)?;
    }
    Err(jni::errors::Error::JavaException)
}

fn at_site<'j, T>(
    env: &mut JNIEnv<'j>,
    line: i32,
    op: impl FnOnce(&mut JNIEnv<'j>) -> Result<T>,
) -> Result<T> {
    let result = op(env);
    if result.is_err() {
        restore_loop_site(env, line);
    }
    result
}
/// The upstream enhanced-for owns these calls. Preserve the actual throwing
/// accessor, exception, cause and suppressed exceptions, replacing only the
/// contiguous frames introduced by the JNI data transport.
fn restore_loop_site(env: &mut JNIEnv, line: i32) {
    use crate::java_stack_trace::{visit_pending, Site};
    use crate::reference_types::{text, HtsResult};
    use jni::objects::JObjectArray;
    const ANNOTATION: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.SampleList";
    const ADAPTER: &str = "org.biocodecommons.rugatk.bridge.NativeOrderedGenotypeConsumer";
    let Ok(original) = env.exception_occurred() else {
        return;
    };
    if original.is_null() {
        return;
    }
    let changed = visit_pending(env, |e, throwable| {
        let frames = JObjectArray::from(
            e.call_method(
                throwable,
                "getStackTrace",
                "()[Ljava/lang/StackTraceElement;",
                &[],
            )?
            .l()?,
        );
        let count = e.get_array_length(&frames)?;
        for n in 0..count {
            let caller = e.get_object_array_element(&frames, n)?;
            if text(e, &caller, "getClassName")? != ANNOTATION
                || text(e, &caller, "getMethodName")? != "annotate"
                || n == 0
            {
                continue;
            }
            let bridge = e.get_object_array_element(&frames, n - 1)?;
            if text(e, &bridge, "getClassName")? != "org.broadinstitute.hellbender.rust.Annotations"
                || text(e, &bridge, "getMethodName")? != "sampleList"
                || !e.call_method(bridge, "isNativeMethod", "()Z", &[])?.z()?
            {
                continue;
            }
            let mut start = n - 1;
            if start >= 1 {
                let iter = e.get_object_array_element(&frames, start - 1)?;
                if text(e, &iter, "getClassName")? == "java.util.Iterator"
                    && text(e, &iter, "getMethodName")? == "forEachRemaining"
                {
                    start -= 1;
                    if start >= 1 {
                        let sink = e.get_object_array_element(&frames, start - 1)?;
                        if text(e, &sink, "getClassName")? == ADAPTER
                            && text(e, &sink, "getMethodName")? == "accept"
                        {
                            start -= 1;
                        }
                    }
                }
            }
            if start > 0 {
                let adapter = e.get_object_array_element(&frames, start - 1)?;
                if text(e, &adapter, "getClassName")? == ADAPTER
                    && matches!(
                        text(e, &adapter, "getMethodName")?.as_str(),
                        "cast" | "nullReference"
                    )
                {
                    start -= 1;
                }
            }
            let trimmed = count - (n - start);
            let out =
                e.new_object_array(trimmed, "java/lang/StackTraceElement", JObject::null())?;
            for i in 0..trimmed {
                e.with_local_frame(8, |e| -> HtsResult<()> {
                    let entry = if i == start {
                        Site::new(ANNOTATION, "annotate", "SampleList.java", line).element(e)?
                    } else {
                        e.get_object_array_element(
                            &frames,
                            if i < start { i } else { i + n - start },
                        )?
                    };
                    e.set_object_array_element(&out, i, entry)?;
                    Ok(())
                })?;
            }
            e.call_method(
                throwable,
                "setStackTrace",
                "([Ljava/lang/StackTraceElement;)V",
                &[(&out).into()],
            )?;
            break;
        }
        Ok(())
    });
    if changed.is_err() {
        let _ = env.exception_clear();
        let _ = env.throw(original);
    }
}
