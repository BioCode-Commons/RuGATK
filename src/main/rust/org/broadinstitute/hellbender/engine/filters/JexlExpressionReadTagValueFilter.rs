//! JexlExpressionReadTagValueFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const filterExpressions: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-expression",
        short: "",
        kind: "String",
        doc: "One or more JEXL expressions used to filter",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("JexlExpressionReadTagValueFilter"),
                member: "filterExpressions",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: false,
                expand: true,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

// Implementation lives with the argument declaration. No application classes
// are generated or loaded into the JVM. The original JEXL engine evaluates
// expressions against a JDK interface proxy backed by the current SAMRecord.
#[cfg(feature = "htsjdk-jni")]
mod evaluation {
    use crate::{
        reference_types::{text, Failure, HtsResult},
        sam_record_read::ReadData,
    };
    use jni::{
        objects::{GlobalRef, JObject, JValue},
        JNIEnv,
    };
    type Obj<'j> = JObject<'j>;
    const HANDLES: &str = "java/lang/invoke/MethodHandles";
    const MH: &str = "Ljava/lang/invoke/MethodHandle;";
    const CLASS: &str = "Ljava/lang/Class;";
    const MT: &str = "Ljava/lang/invoke/MethodType;";
    const OBJ: &str = "Ljava/lang/Object;";
    const STR: &str = "Ljava/lang/String;";
    const ARGS: &str = "[Ljava/lang/Object;";
    const CONTEXT: &str = "org/apache/commons/jexl2/JexlContext";
    const OWNER: &str =
        "org.broadinstitute.hellbender.engine.filters.JexlExpressionReadTagValueFilter";
    struct Handles<'j> {
        lookup: Obj<'j>,
        loader: Obj<'j>,
    }
    impl<'j> Handles<'j> {
        fn new(env: &mut JNIEnv<'j>) -> HtsResult<Self> {
            let lookup = env
                .call_static_method(
                    HANDLES,
                    "publicLookup",
                    "()Ljava/lang/invoke/MethodHandles$Lookup;",
                    &[],
                )?
                .l()?;
            let loader = env
                .call_static_method(
                    "java/lang/ClassLoader",
                    "getSystemClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            Ok(Self { lookup, loader })
        }
        fn ty(&self, env: &mut JNIEnv<'j>, desc: &str) -> HtsResult<Obj<'j>> {
            let s = env.new_string(desc)?;
            Ok(env
                .call_static_method(
                    "java/lang/invoke/MethodType",
                    "fromMethodDescriptorString",
                    format!("({STR}Ljava/lang/ClassLoader;){MT}"),
                    &[(&s).into(), (&self.loader).into()],
                )?
                .l()?)
        }
        fn find(
            &self,
            env: &mut JNIEnv<'j>,
            class: &str,
            op: &str,
            name: &str,
            desc: &str,
        ) -> HtsResult<Obj<'j>> {
            let class = env.find_class(class)?;
            let t = self.ty(env, desc)?;
            if op == "findConstructor" {
                return Ok(env
                    .call_method(
                        &self.lookup,
                        op,
                        format!("({CLASS}{MT}){MH}"),
                        &[(&class).into(), (&t).into()],
                    )?
                    .l()?);
            }
            let m = env.new_string(name)?;
            Ok(env
                .call_method(
                    &self.lookup,
                    op,
                    format!("({CLASS}{STR}{MT}){MH}"),
                    &[(&class).into(), (&m).into(), (&t).into()],
                )?
                .l()?)
        }
        fn adapt(&self, env: &mut JNIEnv<'j>, handle: &Obj, desc: &str) -> HtsResult<Obj<'j>> {
            let t = self.ty(env, desc)?;
            Ok(env
                .call_method(handle, "asType", format!("({MT}){MH}"), &[(&t).into()])?
                .l()?)
        }
        fn action(&self, env: &mut JNIEnv<'j>, function: &Obj, n: i32) -> HtsResult<Obj<'j>> {
            let objects = env.find_class(ARGS)?;
            let spread = env
                .call_method(
                    function,
                    "asSpreader",
                    format!("({CLASS}I){MH}"),
                    &[(&objects).into(), n.into()],
                )?
                .l()?;
            self.adapt(env, &spread, &format!("({ARGS}){OBJ}"))
        }
    }
    fn bind<'j>(env: &mut JNIEnv<'j>, mh: &Obj, x: &Obj) -> HtsResult<Obj<'j>> {
        Ok(env
            .call_method(mh, "bindTo", format!("({OBJ}){MH}"), &[x.into()])?
            .l()?)
    }
    fn insert<'j>(env: &mut JNIEnv<'j>, mh: &Obj, at: i32, x: &Obj) -> HtsResult<Obj<'j>> {
        let args = env.new_object_array(1, "java/lang/Object", x)?;
        Ok(env
            .call_static_method(
                HANDLES,
                "insertArguments",
                format!("({MH}I{ARGS}){MH}"),
                &[mh.into(), at.into(), (&args).into()],
            )?
            .l()?)
    }
    fn ignore<'j>(env: &mut JNIEnv<'j>, mh: &Obj, at: i32, types: &[&str]) -> HtsResult<Obj<'j>> {
        let classes = env.new_object_array(types.len() as i32, "java/lang/Class", Obj::null())?;
        for (i, t) in types.iter().enumerate() {
            let cls = env.find_class(*t)?;
            env.set_object_array_element(&classes, i as i32, &cls)?;
        }
        Ok(env
            .call_static_method(
                HANDLES,
                "dropArguments",
                format!("({MH}I[{CLASS}){MH}"),
                &[mh.into(), at.into(), (&classes).into()],
            )?
            .l()?)
    }
    fn then<'j>(env: &mut JNIEnv<'j>, a: &Obj, b: &Obj) -> HtsResult<Obj<'j>> {
        Ok(env
            .call_static_method(
                HANDLES,
                "filterReturnValue",
                format!("({MH}{MH}){MH}"),
                &[a.into(), b.into()],
            )?
            .l()?)
    }
    fn choose<'j>(env: &mut JNIEnv<'j>, test: &Obj, yes: &Obj, no: &Obj) -> HtsResult<Obj<'j>> {
        Ok(env
            .call_static_method(
                HANDLES,
                "guardWithTest",
                format!("({MH}{MH}{MH}){MH}"),
                &[test.into(), yes.into(), no.into()],
            )?
            .l()?)
    }
    fn constant<'j>(env: &mut JNIEnv<'j>, class: &str, v: &Obj) -> HtsResult<Obj<'j>> {
        let cls = env.find_class(class)?;
        Ok(env
            .call_static_method(
                HANDLES,
                "constant",
                format!("({CLASS}{OBJ}){MH}"),
                &[(&cls).into(), v.into()],
            )?
            .l()?)
    }

    /// GATKReadJexlContext.get and .has call assertAttributeNameIsLegal
    /// before consulting SAMRecord. Preserve lazy validation and JEXL short circuiting.
    fn tag_getter<'j>(
        env: &mut JNIEnv<'j>,
        h: &Handles<'j>,
        current: &Obj,
        nonnull: &Obj,
    ) -> HtsResult<Obj<'j>> {
        let atomic = h.find(
            env,
            "java/util/concurrent/atomic/AtomicReference",
            "findVirtual",
            "get",
            &format!("(){OBJ}"),
        )?;
        let bound = bind(env, &atomic, current)?;
        let record = h.adapt(env, &bound, "()Lhtsjdk/samtools/SAMRecord;")?;
        let get = h.find(
            env,
            "htsjdk/samtools/SAMRecord",
            "findVirtual",
            "getAttribute",
            &format!("({STR}){OBJ}"),
        )?;
        let getter = env
            .call_static_method(
                HANDLES,
                "collectArguments",
                format!("({MH}I{MH}){MH}"),
                &[(&get).into(), 0.into(), (&record).into()],
            )?
            .l()?;
        // Character.isLetter(char) / isLetterOrDigit(char) operate on two UTF-16
        // code units. Supplementary characters are excluded even when matched by \p{L}.
        let regex = env.new_string(r"[\p{L}&&[\u0000-\uFFFF]][[\p{L}\p{Nd}]&&[\u0000-\uFFFF]]")?;
        let pattern = env
            .call_static_method(
                "java/util/regex/Pattern",
                "compile",
                "(Ljava/lang/String;)Ljava/util/regex/Pattern;",
                &[(&regex).into()],
            )?
            .l()?;
        let predicate = env
            .call_method(
                &pattern,
                "asMatchPredicate",
                "()Ljava/util/function/Predicate;",
                &[],
            )?
            .l()?;
        let test = h.find(
            env,
            "java/util/function/Predicate",
            "findVirtual",
            "test",
            &format!("({OBJ})Z"),
        )?;
        let test = bind(env, &test, &predicate)?;
        let test = h.adapt(env, &test, &format!("({STR})Z"))?;
        let nonnull = h.adapt(env, nonnull, &format!("({STR})Z"))?;
        let false_bool = env
            .get_static_field("java/lang/Boolean", "FALSE", "Ljava/lang/Boolean;")?
            .l()?;
        let f = constant(env, "java/lang/Boolean", &false_bool)?;
        let f = h.adapt(env, &f, "()Z")?;
        let f = ignore(env, &f, 0, &["java/lang/String"])?;
        let valid = choose(env, &nonnull, &test, &f)?;
        let concat = h.find(
            env,
            "java/lang/String",
            "findVirtual",
            "concat",
            &format!("({STR}){STR}"),
        )?;
        let prefix = env.new_string("Read attribute ")?;
        let suffix=env.new_string(" invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/")?;
        let prefix = bind(env, &concat, &prefix)?;
        let suffix = insert(env, &concat, 1, &suffix)?;
        let value = h.find(
            env,
            "java/lang/String",
            "findStatic",
            "valueOf",
            &format!("({OBJ}){STR}"),
        )?;
        let value = h.adapt(env, &value, &format!("({STR}){STR}"))?;
        let msg = then(env, &value, &prefix)?;
        let msg = then(env, &msg, &suffix)?;
        let fail = illegal_argument(env, h, &msg)?;
        choose(env, &valid, &getter, &fail)
    }

    fn illegal_argument<'j>(
        env: &mut JNIEnv<'j>,
        h: &Handles<'j>,
        message: &Obj,
    ) -> HtsResult<Obj<'j>> {
        let cl = "java/lang/IllegalArgumentException";
        let make = h.find(env, cl, "findConstructor", "", &format!("({STR})V"))?;
        let build = then(env, message, &make)?;
        let returns = env.find_class("java/lang/Object")?;
        let throws = env.find_class(cl)?;
        let raise = env
            .call_static_method(
                HANDLES,
                "throwException",
                format!("({CLASS}{CLASS}){MH}"),
                &[(&returns).into(), (&throws).into()],
            )?
            .l()?;
        then(env, &build, &raise)
    }

    /// SAMRecordToGATKReadAdapter.getAttributeAsString returns null for an absent
    /// tag and decodes byte[] as UTF-8; all other objects use their own toString.
    fn string_value<'j>(
        env: &mut JNIEnv<'j>,
        h: &Handles<'j>,
        nonnull: &Obj,
    ) -> HtsResult<Obj<'j>> {
        let bytes = env.find_class("[B")?;
        let instance = h.find(
            env,
            "java/lang/Class",
            "findVirtual",
            "isInstance",
            &format!("({OBJ})Z"),
        )?;
        let is_bytes = bind(env, &instance, &bytes)?;
        let utf8 = env
            .get_static_field(
                "java/nio/charset/StandardCharsets",
                "UTF_8",
                "Ljava/nio/charset/Charset;",
            )?
            .l()?;
        let constructor = h.find(
            env,
            "java/lang/String",
            "findConstructor",
            "",
            "([BLjava/nio/charset/Charset;)V",
        )?;
        let decoded = insert(env, &constructor, 1, &utf8)?;
        let decoded = h.adapt(env, &decoded, &format!("({OBJ}){STR}"))?;
        let to_s = h.find(
            env,
            "java/lang/Object",
            "findVirtual",
            "toString",
            &format!("(){STR}"),
        )?;
        let conv = choose(env, &is_bytes, &decoded, &to_s)?;
        let nil = constant(env, "java/lang/String", &Obj::null())?;
        let nil = ignore(env, &nil, 0, &["java/lang/Object"])?;
        choose(env, nonnull, &conv, &nil)
    }

    /// Dispatch the three interface methods using public JDK method handles, so
    /// the original JEXL engine performs tag lookups only when evaluation requests one.
    fn context<'j>(env: &mut JNIEnv<'j>, current: &Obj) -> HtsResult<Obj<'j>> {
        let h = Handles::new(env)?;
        let nonnull = h.find(
            env,
            "java/util/Objects",
            "findStatic",
            "nonNull",
            &format!("({OBJ})Z"),
        )?;
        let raw = tag_getter(env, &h, current, &nonnull)?;
        let conv = string_value(env, &h, &nonnull)?;
        let get = then(env, &raw, &conv)?;
        let has = then(env, &raw, &nonnull)?;
        let msg = env.new_string("setting attributes is not allowed")?;
        let message = constant(env, "java/lang/String", &msg)?;
        let throw = illegal_argument(env, &h, &message)?;
        let set = ignore(env, &throw, 0, &["java/lang/String", "java/lang/Object"])?;
        let actions = env.new_object("java/util/HashMap", "()V", &[])?;
        for (name, target, arity) in [("get", get, 1), ("has", has, 1), ("set", set, 2)] {
            let action = h.action(env, &target, arity)?;
            let name = env.new_string(name)?;
            env.call_method(
                &actions,
                "put",
                format!("({OBJ}{OBJ}){OBJ}"),
                &[(&name).into(), (&action).into()],
            )?;
        }
        let name = h.find(
            env,
            "java/lang/reflect/Method",
            "findVirtual",
            "getName",
            &format!("(){STR}"),
        )?;
        let lookup = h.find(
            env,
            "java/util/Map",
            "findVirtual",
            "get",
            &format!("({OBJ}){OBJ}"),
        )?;
        let lookup = bind(env, &lookup, &actions)?;
        let lookup = h.adapt(env, &lookup, &format!("({STR}){MH}"))?;
        let lookup = then(env, &name, &lookup)?;
        let sig = h.ty(env, &format!("({ARGS}){OBJ}"))?;
        let invoke = env
            .call_static_method(
                HANDLES,
                "exactInvoker",
                format!("({MT}){MH}"),
                &[(&sig).into()],
            )?
            .l()?;
        let filter = env.new_object_array(1, "java/lang/invoke/MethodHandle", &lookup)?;
        let dispatch = env
            .call_static_method(
                HANDLES,
                "filterArguments",
                format!("({MH}I[{MH}){MH}"),
                &[(&invoke).into(), 0.into(), (&filter).into()],
            )?
            .l()?;
        let dispatch = ignore(env, &dispatch, 0, &["java/lang/Object"])?;
        let handler_class = env.find_class("java/lang/reflect/InvocationHandler")?;
        let handler = env
            .call_static_method(
                "java/lang/invoke/MethodHandleProxies",
                "asInterfaceInstance",
                format!("({CLASS}{MH}){OBJ}"),
                &[(&handler_class).into(), (&dispatch).into()],
            )?
            .l()?;
        let interface = env.find_class(CONTEXT)?;
        let interfaces = env.new_object_array(1, "java/lang/Class", &interface)?;
        Ok(env
            .call_static_method(
                "java/lang/reflect/Proxy",
                "newProxyInstance",
                format!(
                    "(Ljava/lang/ClassLoader;[{CLASS}Ljava/lang/reflect/InvocationHandler;){OBJ}"
                ),
                &[(&h.loader).into(), (&interfaces).into(), (&handler).into()],
            )?
            .l()?)
    }

    use crate::java_stack_trace::{self, AtJavaSite, Site};
    use jni::objects::JObjectArray;
    const JEXL_CLASS: &str =
        "org.broadinstitute.hellbender.engine.filters.JexlExpressionReadTagValueFilter";
    fn source_site(
        class: &'static str,
        method: &'static str,
        file: &'static str,
        line: i32,
    ) -> Site {
        Site::new(class, method, file, line)
    }
    fn jexl_site(method: &'static str, line: i32) -> Site {
        source_site(
            JEXL_CLASS,
            method,
            "JexlExpressionReadTagValueFilter.java",
            line,
        )
    }
    fn interface<'j>(env: &mut JNIEnv<'j>, name: &str, handle: &JObject) -> HtsResult<JObject<'j>> {
        let cl = env.find_class(name)?;
        Ok(env
            .call_static_method(
                "java/lang/invoke/MethodHandleProxies",
                "asInterfaceInstance",
                format!("({CLASS}{MH}){OBJ}"),
                &[(&cl).into(), handle.into()],
            )?
            .l()?)
    }
    // Use the release's Lazy.get: JEXL compilation begins on the first read that reaches the filter.
    fn compile<'j>(
        env: &mut JNIEnv<'j>,
        engine: &JObject,
        expr: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let h = Handles::new(env)?;
        let method = h.find(
            env,
            "org/apache/commons/jexl2/JexlEngine",
            "findVirtual",
            "createExpression",
            "(Ljava/lang/String;)Lorg/apache/commons/jexl2/Expression;",
        )?;
        let method = bind(env, &method, engine)?;
        let method = bind(env, &method, expr)?;
        let supply = interface(env, "java/util/function/Supplier", &method)?;
        let lazy = env.new_object(
            "htsjdk/samtools/util/Lazy",
            "(Ljava/util/function/Supplier;)V",
            &[(&supply).into()],
        )?;
        Ok(env
            .call_method(&lazy, "get", "()Ljava/lang/Object;", &[])
            .at(env, jexl_site("test", 85))?
            .l()?)
    }

    // Collect the live JDK frames without throwing an exception or reading another input record.
    fn stack_snapshot<'j>(env: &mut JNIEnv<'j>, h: &Handles<'j>) -> HtsResult<(Obj<'j>, Obj<'j>)> {
        // ThreadMXBean snapshots the current thread without allocating a Throwable. Its
        // explicit depth is independent of -XX:MaxJavaStackTraceDepth on the original error.
        let thread = env.call_static_method("java/lang/Thread", "currentThread", "()Ljava/lang/Thread;", &[])?.l()?;
        let id = env.call_method(thread, "getId", "()J", &[])?.j()?;
        let id = env.call_static_method("java/lang/Long", "valueOf", "(J)Ljava/lang/Long;", &[id.into()])?.l()?;
        let limit = env.call_static_method("java/lang/Integer", "valueOf", "(I)Ljava/lang/Integer;", &[i32::MAX.into()])?.l()?;
        let bean = env.call_static_method("java/lang/management/ManagementFactory", "getThreadMXBean",
            "()Ljava/lang/management/ThreadMXBean;", &[])?.l()?;
        let info = h.find(env, "java/lang/management/ThreadMXBean", "findVirtual", "getThreadInfo",
            "(JI)Ljava/lang/management/ThreadInfo;")?;
        let info = bind(env, &info, &bean)?;
        let info = insert(env, &info, 0, &id)?;
        let info = insert(env, &info, 0, &limit)?;
        let trace = h.find(env, "java/lang/management/ThreadInfo", "findVirtual", "getStackTrace",
            "()[Ljava/lang/StackTraceElement;")?;
        let capture = then(env, &info, &trace)?;
        let snapshot = env.new_object("java/util/concurrent/atomic/AtomicReference", "()V", &[])?;
        let set = h.find(env, "java/util/concurrent/atomic/AtomicReference", "findVirtual",
            "set", "(Ljava/lang/Object;)V")?;
        let set = bind(env, &set, &snapshot)?;
        let set = h.adapt(env, &set, "([Ljava/lang/StackTraceElement;)V")?;
        Ok((snapshot, then(env, &capture, &set)?))
    }

    fn frames_between(env: &mut JNIEnv, snapshot: &JObject, start: (&str, &str),
        end: (&str, &str)) -> HtsResult<Vec<GlobalRef>> {
        let trace = JObjectArray::from(env.call_method(snapshot, "get", "()Ljava/lang/Object;", &[])?.l()?);
        let count = env.get_array_length(&trace)?;
        let mut frames = Vec::new();
        for i in 0..count {
            let frame = env.get_object_array_element(&trace, i)?;
            let frame = env.auto_local(frame);
            let owner = text(env, &frame, "getClassName")?;
            let method = text(env, &frame, "getMethodName")?;
            let site = (owner.as_str(), method.as_str());
            if !frames.is_empty() || site == start {
                // ThreadInfo includes the runtime version. Throwable omits it for
                // java.base on the pinned JVM. Preserve the actual class, method and line.
                let module = env.call_method(&frame, "getModuleName", "()Ljava/lang/String;", &[])?.l()?;
                if text(env, &frame, "getModuleName")? != "java.base" {
                    return Err("Unexpected module in read traversal".into());
                }
                let file = env.call_method(&frame, "getFileName", "()Ljava/lang/String;", &[])?.l()?;
                let line = env.call_method(&frame, "getLineNumber", "()I", &[])?.i()?;
                let class = env.new_string(&owner)?;
                let name = env.new_string(&method)?;
                let null = JObject::null();
                let element = env.new_object("java/lang/StackTraceElement",
                    "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",
                    &[(&null).into(), (&module).into(), (&null).into(), (&class).into(),
                      (&name).into(), (&file).into(), line.into()])?;
                frames.push(env.new_global_ref(element)?);
                if site == end { return Ok(frames); }
            }
        }
        Err("Missing JDK caller in the read traversal snapshot".into())
    }

    pub(crate) fn iterable_spliterator_frame(env: &mut JNIEnv) -> HtsResult<GlobalRef> {
        let h = Handles::new(env)?;
        let (snapshot, save) = stack_snapshot(env, &h)?;
        let iterator = env.call_static_method("java/util/Collections", "emptyIterator",
            "()Ljava/util/Iterator;", &[])?.l()?;
        let fixed = constant(env, "java/util/Iterator", &iterator)?;
        let capture = then(env, &save, &fixed)?;
        let iterable = interface(env, "java/lang/Iterable", &capture)?;
        env.call_method(iterable, "spliterator", "()Ljava/util/Spliterator;", &[])?;
        let site = ("java.lang.Iterable", "spliterator");
        Ok(frames_between(env, &snapshot, site, site)?.remove(0))
    }

    // Capture the stream before applying the VM's depth limit to the full wrapper stack.
    pub(crate) fn variant_apply_frames(env: &mut JNIEnv, record: &JObject) -> HtsResult<Vec<GlobalRef>> {
        apply_frames(env, record, true, false)
    }

    pub(crate) fn ordered_apply_frames(
        env: &mut JNIEnv,
        record: &JObject,
        by_variant: bool,
    ) -> HtsResult<Vec<GlobalRef>> {
        apply_frames(env, record, by_variant, true)
    }

    fn apply_frames(
        env: &mut JNIEnv,
        record: &JObject,
        maps: bool,
        ordered: bool,
    ) -> HtsResult<Vec<GlobalRef>> {
        let h = Handles::new(env)?;
        let (snapshot, save) = stack_snapshot(env, &h)?;
        let capture = ignore(env, &save, 0, &["java/lang/Object"])?;
        let consumer = interface(env, "java/util/function/Consumer", &capture)?;
        crate::numt_diagnostics::visit_variant_stream(env, record, &consumer, maps, ordered)?;
        if maps {
            let terminal = if ordered { "forEachOrdered" } else { "forEach" };
            frames_between(env, &snapshot, ("java.util.stream.ForEachOps$ForEachOp$OfRef", "accept"),
                ("java.util.stream.ReferencePipeline", terminal))
        } else {
            frames_between(env, &snapshot, ("java.util.Iterator", "forEachRemaining"),
                ("java.util.stream.ReferencePipeline$Head", "forEachOrdered"))
        }
    }

    pub(crate) fn read_iterator_next_frames(env: &mut JNIEnv) -> HtsResult<Vec<GlobalRef>> {
        let h = Handles::new(env)?;
        let (snapshot, save) = stack_snapshot(env, &h)?;
        let capture = ignore(env, &save, 0, &["java/lang/Object"])?;
        let consumer = interface(env, "java/util/function/Consumer", &capture)?;
        let list = env.call_static_method("java/util/Collections", "singletonList",
            "(Ljava/lang/Object;)Ljava/util/List;", &[(&snapshot).into()])?.l()?;
        let it = env.call_method(list, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        // PeekableIterator inherits Iterator.forEachRemaining, as SAMRecordToReadIterator does.
        let it = env.new_object("htsjdk/samtools/util/PeekableIterator",
            "(Ljava/util/Iterator;)V", &[(&it).into()])?;
        let split = env.call_static_method("java/util/Spliterators", "spliteratorUnknownSize",
            "(Ljava/util/Iterator;I)Ljava/util/Spliterator;", &[(&it).into(), 0.into()])?.l()?;
        let stream = env.call_static_method("java/util/stream/StreamSupport", "stream",
            "(Ljava/util/Spliterator;Z)Ljava/util/stream/Stream;", &[(&split).into(), false.into()])?.l()?;
        let identity = env.call_static_method("java/util/function/Function", "identity",
            "()Ljava/util/function/Function;", &[])?.l()?;
        let mapped = env.call_method(stream, "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;", &[(&identity).into()])?.l()?;
        // next() and Consumer.accept() are on the same line in the pinned JDK's default iterator.
        env.call_method(mapped, "forEach", "(Ljava/util/function/Consumer;)V", &[(&consumer).into()])?;
        frames_between(env, &snapshot, ("java.util.Iterator", "forEachRemaining"),
            ("java.util.stream.ReferencePipeline", "forEach"))
    }

    // When the native filter loop propagates an exception, pass that same throwable and
    // failing SAMRecord through the JDK stream operations of ReadWalker.getTransformedReadStream.
    // The JDK supplies its own source locations, module metadata and implementation-specific frames.
    pub(crate) fn stream_frames<'j>(
        env: &mut JNIEnv<'j>,
        record: &JObject,
        thrown: &JObject,
        at_apply: bool,
    ) -> HtsResult<Vec<GlobalRef>> {
        let handles = Handles::new(env)?;
        let capture = env.new_object("java/lang/Throwable", "()V", &[])?;
        let fill = handles.find(
            env,
            "java/lang/Throwable",
            "findVirtual",
            "fillInStackTrace",
            "()Ljava/lang/Throwable;",
        )?;
        let fill = bind(env, &fill, &capture)?;
        let original = constant(env, "java/lang/Throwable", thrown)?;
        let original = ignore(env, &original, 0, &["java/lang/Throwable"])?;
        let save = then(env, &fill, &original)?;
        let boolean = env
            .get_static_field("java/lang/Boolean", "TYPE", CLASS)?
            .l()?;
        let throwable = env.find_class("java/lang/Throwable")?;
        let unconditionally_throw = env
            .call_static_method(
                HANDLES,
                "throwException",
                format!("({CLASS}{CLASS}){MH}"),
                &[(&boolean).into(), (&throwable).into()],
            )?
            .l()?;
        let predicate = then(env, &save, &unconditionally_throw)?;
        let predicate = ignore(env, &predicate, 0, &["java/lang/Object"])?;
        let (predicate, throwing_consumer) = if at_apply {
            let accepted = env
                .call_static_method(
                    "java/util/function/Predicate",
                    "isEqual",
                    "(Ljava/lang/Object;)Ljava/util/function/Predicate;",
                    &[record.into()],
                )?
                .l()?;
            let consumer = interface(env, "java/util/function/Consumer", &predicate)?;
            (accepted, Some(consumer))
        } else {
            (
                interface(env, "java/util/function/Predicate", &predicate)?,
                None,
            )
        };
        let sink = env.new_object("java/util/concurrent/atomic/AtomicReference", "()V", &[])?;
        let set = handles.find(
            env,
            "java/util/concurrent/atomic/AtomicReference",
            "findVirtual",
            "set",
            "(Ljava/lang/Object;)V",
        )?;
        let set = bind(env, &set, &sink)?;
        let consumer = interface(env, "java/util/function/Consumer", &set)?;
        let list = env
            .call_static_method(
                "java/util/Collections",
                "singletonList",
                "(Ljava/lang/Object;)Ljava/util/List;",
                &[record.into()],
            )?
            .l()?;
        let it = env
            .call_method(&list, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        let it = env.new_object(
            "htsjdk/samtools/util/PeekableIterator",
            "(Ljava/util/Iterator;)V",
            &[(&it).into()],
        )?;
        let split = env
            .call_static_method(
                "java/util/Spliterators",
                "spliteratorUnknownSize",
                "(Ljava/util/Iterator;I)Ljava/util/Spliterator;",
                &[(&it).into(), 0.into()],
            )?
            .l()?;
        let stream = env
            .call_static_method(
                "java/util/stream/StreamSupport",
                "stream",
                "(Ljava/util/Spliterator;Z)Ljava/util/stream/Stream;",
                &[(&split).into(), false.into()],
            )?
            .l()?;
        let identity = env
            .call_static_method(
                "java/util/function/Function",
                "identity",
                "()Ljava/util/function/Function;",
                &[],
            )?
            .l()?;
        let mapped = env
            .call_method(
                &stream,
                "map",
                "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
                &[(&identity).into()],
            )?
            .l()?;
        let filtered = env
            .call_method(
                &mapped,
                "filter",
                "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
                &[(&predicate).into()],
            )?
            .l()?;
        let (terminal_stream, terminal_consumer) = if let Some(consumer) = throwing_consumer {
            let transformed = env
                .call_method(
                    &filtered,
                    "map",
                    "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
                    &[(&identity).into()],
                )?
                .l()?;
            (transformed, consumer)
        } else {
            (filtered, consumer)
        };
        let result = env.call_method(
            &terminal_stream,
            "forEach",
            "(Ljava/util/function/Consumer;)V",
            &[(&terminal_consumer).into()],
        );
        if result.is_ok() || !env.exception_check()? {
            return Err("JDK traversal did not propagate the read exception".into());
        }
        let pending = env.exception_occurred()?;
        env.exception_clear()?;
        if !env.is_same_object(&pending, thrown)? {
            env.throw(pending)?;
            return Err("JDK traversal raised a different exception".into());
        }
        captured_frames(env, &capture, "java.util.stream.")
    }

    pub(crate) enum CollectionCallback<'a> {
        MapToList(&'a JObject<'a>),
        ReadSplitKey,
        UnknownWriter,
        CloseWriter,
    }

    // Re-enter the actual JDK collection only while reconstructing a failed
    // Rust callback. Its stack elements include this runtime's own line/module data.
    pub(crate) fn collection_frames(
        env: &mut JNIEnv,
        path: CollectionCallback<'_>,
    ) -> HtsResult<Vec<GlobalRef>> {
        let handles = Handles::new(env)?;
        let capture = env.new_object("java/lang/Throwable", "()V", &[])?;
        let fill = handles.find(
            env,
            "java/lang/Throwable",
            "findVirtual",
            "fillInStackTrace",
            "()Ljava/lang/Throwable;",
        )?;
        let bound = bind(env, &fill, &capture)?;
        let callback = ignore(env, &bound, 0, &["java/lang/Object"])?;
        match path {
            CollectionCallback::MapToList(list) => {
                // Only the first element reaches the mapper before its exception.
                let first = env.call_method(list, "subList", "(II)Ljava/util/List;",
                    &[0.into(), 1.into()])?.l()?;
                let stream = env.call_method(first, "stream", "()Ljava/util/stream/Stream;", &[])?.l()?;
                let mapper = interface(env, "java/util/function/Function", &callback)?;
                let mapped = env.call_method(stream, "map",
                    "(Ljava/util/function/Function;)Ljava/util/stream/Stream;", &[(&mapper).into()])?.l()?;
                let collector = env.call_static_method("java/util/stream/Collectors", "toList",
                    "()Ljava/util/stream/Collector;", &[])?.l()?;
                env.call_method(mapped, "collect", "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
                    &[(&collector).into()])?;
                captured_frames(env, &capture, "java.util.stream.")
            }
            CollectionCallback::ReadSplitKey => {
                let list = env.new_object("java/util/ArrayList", "()V", &[])?;
                env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&capture).into()])?;
                let stream = env
                    .call_method(&list, "stream", "()Ljava/util/stream/Stream;", &[])?
                    .l()?;
                let mapper = interface(env, "java/util/function/Function", &callback)?;
                let mapped = env
                    .call_method(
                        stream,
                        "map",
                        "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
                        &[(&mapper).into()],
                    )?
                    .l()?;
                let first = constant(env, "java/lang/Object", &capture)?;
                let first = ignore(env, &first, 0, &["java/lang/Object", "java/lang/Object"])?;
                let reduce = interface(env, "java/util/function/BinaryOperator", &first)?;
                env.call_method(
                    mapped,
                    "reduce",
                    "(Ljava/lang/Object;Ljava/util/function/BinaryOperator;)Ljava/lang/Object;",
                    &[(&capture).into(), (&reduce).into()],
                )?;
                captured_frames(env, &capture, "java.util.stream.")
            }
            CollectionCallback::UnknownWriter => {
                let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
                let mapper = interface(env, "java/util/function/Function", &callback)?;
                env.call_method(
                    map,
                    "computeIfAbsent",
                    "(Ljava/lang/Object;Ljava/util/function/Function;)Ljava/lang/Object;",
                    &[(&capture).into(), (&mapper).into()],
                )?;
                captured_frames(env, &capture, "java.util.HashMap")
            }
            CollectionCallback::CloseWriter => {
                let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
                env.call_method(
                    &map,
                    "put",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&capture).into(), (&capture).into()],
                )?;
                let values = env
                    .call_method(map, "values", "()Ljava/util/Collection;", &[])?
                    .l()?;
                let action = interface(env, "java/util/function/Consumer", &callback)?;
                env.call_method(
                    values,
                    "forEach",
                    "(Ljava/util/function/Consumer;)V",
                    &[(&action).into()],
                )?;
                captured_frames(env, &capture, "java.util.LinkedHashMap")
            }
        }
    }
    fn captured_frames(
        env: &mut JNIEnv,
        capture: &JObject,
        first_class: &str,
    ) -> HtsResult<Vec<GlobalRef>> {
        let frames = JObjectArray::from(
            env.call_method(
                capture,
                "getStackTrace",
                "()[Ljava/lang/StackTraceElement;",
                &[],
            )?
            .l()?,
        );
        let mut result = Vec::new();
        for i in 0..env.get_array_length(&frames)? {
            let frame = env.get_object_array_element(&frames, i)?;
            if !result.is_empty() || text(env, &frame, "getClassName")?.starts_with(first_class) {
                result.push(env.new_global_ref(frame)?);
            }
        }
        Ok(result)
    }
    fn replace_transport(env: &mut JNIEnv, frames: &[GlobalRef]) -> HtsResult<Vec<GlobalRef>> {
        let mut output = Vec::new();
        let mut i = 0;
        while i < frames.len() {
            let cl = text(env, frames[i].as_obj(), "getClassName")?;
            if cl == "java.lang.invoke.MethodHandleProxies$1" {
                let mut end = i + 1;
                while end < frames.len()
                    && text(env, frames[end].as_obj(), "getClassName")?
                        .split('.')
                        .next_back()
                        .is_some_and(|s| s.starts_with("$Proxy"))
                {
                    end += 1;
                }
                if end > i + 1 && end < frames.len() {
                    let method = text(env, frames[end - 1].as_obj(), "getMethodName")?;
                    let next = text(env, frames[end].as_obj(), "getClassName")?;
                    let context="org.broadinstitute.hellbender.engine.filters.JexlExpressionReadTagValueFilter$GATKReadJexlContext";
                    let adapter =
                        "org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter";
                    let mut sites = Vec::new();
                    if next == "htsjdk.samtools.util.Lazy" && method == "get" {
                        sites.push(jexl_site("lambda$new$0", 37))
                    } else if next.starts_with("org.apache.commons.jexl2.") {
                        if matches!(method.as_str(), "get" | "has") {
                            if i == 0 {
                                sites.push(source_site(
                                    "org.broadinstitute.hellbender.utils.read.ReadUtils",
                                    "assertAttributeNameIsLegal",
                                    "ReadUtils.java",
                                    342,
                                ));
                            }
                            let (m, l, c, cl) = if method == "get" {
                                (
                                    "getAttributeAsString",
                                    if i == 0 { 654 } else { 655 },
                                    "get",
                                    54,
                                )
                            } else {
                                ("hasAttribute", if i == 0 { 606 } else { 607 }, "has", 64)
                            };
                            sites.push(source_site(
                                adapter,
                                m,
                                "SAMRecordToGATKReadAdapter.java",
                                l,
                            ));
                            sites.push(source_site(
                                context,
                                c,
                                "JexlExpressionReadTagValueFilter.java",
                                cl,
                            ));
                        } else if method == "set" {
                            sites.push(source_site(
                                context,
                                "set",
                                "JexlExpressionReadTagValueFilter.java",
                                59,
                            ));
                        }
                    }
                    if !sites.is_empty() {
                        for site in sites {
                            let f = site.element(env)?;
                            output.push(env.new_global_ref(f)?);
                        }
                        i = end;
                        continue;
                    }
                }
            }
            output.push(frames[i].clone());
            i += 1;
        }
        Ok(output)
    }
    pub(crate) fn propagate(
        read: &mut ReadData,
        error: Failure,
        index: usize,
        n: usize,
        invert: bool,
    ) -> Failure {
        let env = &mut *read.env;
        if !env.exception_check().unwrap_or(false) {
            return error;
        }
        let result = env.with_local_frame(384, |env| -> HtsResult<()> {
            let thrown = env.exception_occurred()?;
            env.exception_clear()?;
            let jdk = stream_frames(env, &read.obj, &thrown, false)?;
            env.throw(thrown)?;
            let counting = crate::counting_read_filter::test_callers(index, n, invert);
            java_stack_trace::visit_pending(env, |env, t| {
                let arr = JObjectArray::from(
                    env.call_method(t, "getStackTrace", "()[Ljava/lang/StackTraceElement;", &[])?
                        .l()?,
                );
                let mut frames = Vec::new();
                for i in 0..env.get_array_length(&arr)? {
                    let f = env.get_object_array_element(&arr, i)?;
                    frames.push(env.new_global_ref(f)?);
                }
                let mut frames = replace_transport(env, &frames)?;
                for site in &counting {
                    let f = site.element(env)?;
                    frames.push(env.new_global_ref(f)?);
                }
                frames.extend(jdk.iter().cloned());
                let array = env.new_object_array(
                    frames.len() as i32,
                    "java/lang/StackTraceElement",
                    JObject::null(),
                )?;
                for (i, f) in frames.iter().enumerate() {
                    env.set_object_array_element(&array, i as i32, f)?;
                }
                env.call_method(
                    t,
                    "setStackTrace",
                    "([Ljava/lang/StackTraceElement;)V",
                    &[(&array).into()],
                )?;
                Ok(())
            })?;
            Ok(())
        });
        if let Err(err) = result {
            return crate::reference_types::pending(env, err);
        }
        java_stack_trace::diagnostic(env, error, &java_stack_trace::CallerScope::frames())
    }

    pub(crate) struct JexlExpressionReadTagValueFilter {
        expressions: Vec<GlobalRef>,
        current: GlobalRef,
        context: GlobalRef,
    }
    impl JexlExpressionReadTagValueFilter {
        pub(crate) fn new(env: &mut JNIEnv, raw: &[String]) -> HtsResult<Self> {
            env.with_local_frame(448, |env| -> HtsResult<Self> {
                let lazy = env
                    .get_static_field(
                        "htsjdk/variant/variantcontext/VariantContextUtils",
                        "engine",
                        "Lhtsjdk/samtools/util/Lazy;",
                    )?
                    .l()?;
                let engine = env
                    .call_method(&lazy, "get", format!("(){OBJ}"), &[])?
                    .l()?;
                let mut expressions = Vec::with_capacity(raw.len());
                for s in raw {
                    let exp = env.with_local_frame(16, |env| -> HtsResult<GlobalRef> {
                        let expr = env.new_string(s)?;
                        let compiled = compile(env, &engine, &expr)?;
                        let display = text(env, &compiled, "toString")?;
                        crate::logging_utils::log(
                            env,
                            OWNER,
                            "info",
                            &format!("created jexl: {display}"),
                        )?;
                        Ok(env.new_global_ref(compiled)?)
                    })?;
                    expressions.push(exp);
                }
                let slot =
                    env.new_object("java/util/concurrent/atomic/AtomicReference", "()V", &[])?;
                let ctx = context(env, &slot)?;
                Ok(Self {
                    expressions,
                    current: env.new_global_ref(slot)?,
                    context: env.new_global_ref(ctx)?,
                })
            })
        }
        pub(crate) fn test(&self, read: &mut ReadData) -> HtsResult<bool> {
            read.env.call_method(
                &self.current,
                "set",
                format!("({OBJ})V"),
                &[(&read.obj).into()],
            )?;
            let yes = read
                .env
                .get_static_field("java/lang/Boolean", "TRUE", "Ljava/lang/Boolean;")?
                .l()?;
            for expr in &self.expressions {
                let value = read
                    .env
                    .call_method(
                        expr,
                        "evaluate",
                        "(Lorg/apache/commons/jexl2/JexlContext;)Ljava/lang/Object;",
                        &[JValue::Object(self.context.as_obj())],
                    )
                    .at(read.env, jexl_site("test", 86))?
                    .l()?;
                if value.is_null() {
                    let message = "Cannot invoke \"Object.equals(Object)\" because \"v\" is null";
                    read.env
                        .throw_new("java/lang/NullPointerException", message)?;
                    return Err(
                        jexl_site("test", 87).propagates(read.env, Failure(3, message.into()))
                    );
                }
                if !read
                    .env
                    .call_method(&value, "equals", "(Ljava/lang/Object;)Z", &[(&yes).into()])?
                    .z()?
                {
                    return Ok(false);
                }
            }
            Ok(true)
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) use evaluation::{
    collection_frames, CollectionCallback, iterable_spliterator_frame, read_iterator_next_frames, ordered_apply_frames, variant_apply_frames, propagate, stream_frames, JexlExpressionReadTagValueFilter,
};
